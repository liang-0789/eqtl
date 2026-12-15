# -*- coding: utf-8 -*-

import os, sys, time, random, argparse
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc

sys.stdout.reconfigure(encoding="utf-8")
COLS = ["gene_id", "chromosome", "position", "ref", "alt", "variant", "rsid",
        "maf", "beta", "se", "an"]
CTRL_CAP = 400
HEADER = ("snp\tgene\tensg\ttissue\tchrom\tpos\tref\talt\trsid\t"
          "maf_t\tbeta_t\tse_t\tN_t\tmaf_b\tbeta_b\tse_b\tN_b\tsign_disc\n")


def load_step3(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["sign_disc"]:
                continue

            def gv(k):
                return fl[ix[k]] if (k in ix and ix[k] < len(fl)) else ""
            try:
                tpm = float(gv("tpm"))
            except Exception:
                tpm = float("nan")
            rows.append(dict(gene=gv("gene"), ensg=gv("ensg"), tpm=tpm,
                             disc=(gv("sign_disc").strip().lower() in ("true", "1", "yes"))))
    return rows


def tpm_decile(v, qs):
    if v != v:
        return 0
    return min(sum(1 for q in qs if v > q), 9)


def pick_targets(rows, control_n, seed=42):
    meta = {r["ensg"]: (r["gene"], r["tpm"], r["disc"]) for r in rows}
    disc = [r for r in rows if r["disc"]]
    target = {r["ensg"] for r in disc}
    n_ctrl = (len(disc) if control_n == "auto" else int(control_n or 0))
    n_ctrl = min(n_ctrl, CTRL_CAP)
    got = 0
    if n_ctrl > 0:
        conc = [r for r in rows if not r["disc"]]
        tpms = sorted(r["tpm"] for r in conc if r["tpm"] == r["tpm"])
        qs = [tpms[min(len(tpms) - 1, int(len(tpms) * (i + 1) / 10))] for i in range(10)] if tpms else []
        rng = random.Random(seed)
        buckets = {}
        for r in conc:
            buckets.setdefault(tpm_decile(r["tpm"], qs), []).append(r)
        for b in buckets.values():
            rng.shuffle(b)
        cur = {k: 0 for k in buckets}
        order = sorted(buckets)
        for r in disc:
            if got >= n_ctrl:
                break
            k = tpm_decile(r["tpm"], qs)
            for kk in [k] + [x for x in order if x != k]:
                if kk in buckets and cur[kk] < len(buckets[kk]):
                    target.add(buckets[kk][cur[kk]]["ensg"])
                    cur[kk] += 1
                    got += 1
                    break
    print(f"  [targets] discordant={len(disc)}  matched_control={got}", flush=True)
    return target, meta


def scan_parquet(path, target_ensg):
    
    pf = pq.ParquetFile(path)
    cols = [c for c in COLS if c in pf.schema_arrow.names]
    vs = pa.array(sorted(target_ensg))
    acc = {}
    t0 = time.time()
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        if t.num_rows == 0:
            continue
        t = t.filter(pc.is_in(t.column("gene_id"), value_set=vs))
        if t.num_rows == 0:
            continue
        d = t.to_pydict()
        gs, ch, po = d["gene_id"], d["chromosome"], d["position"]
        rf, al = d["ref"], d["alt"]
        be, se, mf, an = d["beta"], d["se"], d["maf"], d["an"]
        for j in range(t.num_rows):
            g = gs[j]
            gd = acc.get(g)
            if gd is None:
                gd = {}
                acc[g] = gd
            gd[(ch[j], po[j])] = (rf[j], al[j], be[j], se[j], mf[j], an[j])
    n = sum(len(v) for v in acc.values())
    print(f"  [scan] {os.path.basename(path)}: genes={len(acc)} rows={n:,} ({time.time()-t0:.0f}s)", flush=True)
    return acc


def stream_join(blood_parquet, tis, meta, organ, out_path):
    
    pf = pq.ParquetFile(blood_parquet)
    cols = [c for c in COLS if c in pf.schema_arrow.names]
    vs = pa.array(sorted(tis.keys()))
    n_pair = 0
    t0 = time.time()
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(HEADER)
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=cols)
            if t.num_rows == 0:
                continue
            t = t.filter(pc.is_in(t.column("gene_id"), value_set=vs))
            if t.num_rows == 0:
                continue
            d = t.to_pydict()
            gs, ch, po = d["gene_id"], d["chromosome"], d["position"]
            rf, al, rs = d["ref"], d["alt"], d["rsid"]
            be, se, mf, an = d["beta"], d["se"], d["maf"], d["an"]
            for j in range(t.num_rows):
                g = gs[j]
                gd = tis.get(g)
                if gd is None:
                    continue
                key = (ch[j], po[j])
                tv = gd.get(key)
                if tv is None:
                    continue
                if tv[0] == rf[j] and tv[1] == al[j]:
                    sgn = 1
                elif tv[0] == al[j] and tv[1] == rf[j]:
                    sgn = -1
                else:
                    continue
                n_pair += 1
                gname, _, disc = meta.get(g, (g, float("nan"), False))
                nt = (tv[5] / 2.0) if tv[5] else float("nan")
                nb = (an[j] / 2.0) if an[j] else float("nan")
                snp = f"{key[0]}_{key[1]}_{tv[0]}_{tv[1]}"
                f.write(f"{snp}\t{gname}\t{g}\t{organ}\t{key[0]}\t{key[1]}\t{tv[0]}\t{tv[1]}\t{rs[j]}\t"
                        f"{tv[4]:.6g}\t{tv[2]:.6g}\t{tv[3]:.6g}\t{nt:.6g}\t"
                        f"{mf[j]:.6g}\t{be[j]*sgn:.6g}\t{se[j]:.6g}\t{nb:.6g}\t{disc}\n")
    print(f"  [join] {os.path.basename(blood_parquet)}: paired_variants={n_pair:,} ({time.time()-t0:.0f}s)", flush=True)
    return n_pair


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organ", required=True)
    ap.add_argument("--tissue-parquet", required=True)
    ap.add_argument("--blood-parquet", required=True)
    ap.add_argument("--step3", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--control-n", default="0")
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    rows = load_step3(a.step3)
    target, meta = pick_targets(rows, a.control_n, a.seed)

    print(f"[prep] organ={a.organ} target_genes={len(target)}", flush=True)
    tis = scan_parquet(a.tissue_parquet, target)
    tissue_total = sum(len(v) for v in tis.values())
    out = os.path.join(a.out, f"{a.organ}_coloc_input.tsv")
    n_pair = stream_join(a.blood_parquet, tis, meta, a.organ, out)
    print(f"[saved] {out}  paired_variants={n_pair:,} (tissue_total={tissue_total:,})", flush=True)


if __name__ == "__main__":
    main()
# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import glob
import bisect
import argparse
from collections import defaultdict

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
WORK = REF
PANEL = os.path.join(WORK, "panel")
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
PAIRS = ["kidney_vs_colon", "kidney_vs_esophagus", "kidney_vs_atrium",
         "colon_vs_esophagus", "colon_vs_atrium", "atrium_vs_esophagus"]
PAIRS_BLOOD = ["blood_vs_kidney", "blood_vs_colon",
               "blood_vs_esophagus", "blood_vs_atrium"]
CHROMS = ["1", "2", "5", "6", "7", "8", "11", "12", "16", "17", "19"]
MIN_SNPS = 200

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def norm_chrom(c):
    c = str(c).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper()

def is_rsid(s):
    return bool(s) and str(s).strip().lower().startswith("rs")

def valid_chrom(c):
    
    c = norm_chrom(c)
    if c.isdigit():
        return 1 <= int(c) <= 22
    return c in ("X", "Y", "MT")

def collect_pairs():
    
    out = []
    for tag in PAIRS:
        p = os.path.join(RES, "organ_pairs", f"{tag}_stratum.tsv")
        if not os.path.exists(p):
            continue
        for r in rd(p):
            if str(r["same_lead"]).strip().lower() == "true":
                continue
            out.append(("organ-organ", tag, r["gene"], r["rsid_a"], r["rsid_b"]))
    for tag in PAIRS_BLOOD:
        p = os.path.join(RES, "organ_pairs", f"{tag}_stratum.tsv")
        if not os.path.exists(p):
            continue
        for r in rd(p):
            if str(r["same_lead"]).strip().lower() == "true":
                continue
            out.append(("blood-tissue(rand)", tag, r["gene"], r["rsid_a"], r["rsid_b"]))

    blood_lead = {r["gene_id"]: r["rsid"] for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv"))}
    tis_lead = {}
    for o in ORGANS:
        p = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
        if os.path.exists(p):
            tis_lead[o] = {r["gene_id"]: r["rsid"] for r in rd(p)}
    cp = os.path.join(RES, "coloc_out", "all_organs_coloc_blood.tsv")
    for r in rd(cp):
        if r.get("note") != "ok":
            continue
        try:
            if float(r["nsnps"]) < MIN_SNPS:
                continue
        except Exception:
            continue
        o, ensg = r["organ"], r["ensg"]
        ra = blood_lead.get(ensg, "")
        rb = tis_lead.get(o, {}).get(ensg, "")
        if ra == rb:
            continue
        out.append(("blood-tissue(enriched)", f"blood_vs_{o}", ensg, ra, rb))

    clean = [t for t in out if is_rsid(t[3]) and is_rsid(t[4])]
    print(f"[collect] pairs total={len(out)}  with_both_rsid={len(clean)}")
    for layer in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
        n = sum(1 for t in clean if t[0] == layer)
        print(f"    {layer:24} {n}")
    return clean

def build_rsid_chrom(targets):
    
    pos = load_pos()
    if pos:
        m = {rs: pos[rs][0] for rs in targets if rs in pos}
        print(f"  [chrom] 来自 lead_pos.tsv: {len(m):,}/{len(targets):,}")
        return m
    m = {}
    files = sorted(glob.glob(os.path.join(RES, "coloc_input", "*_coloc_input.tsv")))
    files = [p for p in files if "_vs_" not in os.path.basename(p)]
    for p in files:
        n = 0
        with open(p, encoding="utf-8") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(hdr)}
            ic, ir = ix.get("chrom"), ix.get("rsid")
            if ic is None or ir is None:
                continue
            for line in f:
                fl = line.rstrip("\n").split("\t")
                if len(fl) <= max(ic, ir):
                    continue
                rs = fl[ir]
                if rs in targets and rs not in m:
                    m[rs] = norm_chrom(fl[ic])
                n += 1
        print(f"  [scan] {os.path.basename(p)} rows={n:,} rsid_hits_total={len(m):,}")
    bad = sorted({(rs, c) for rs, c in m.items() if not valid_chrom(c)})
    if not m:
        raise SystemExit(
            "[A2] lead_pos.tsv 缺失，且回退扫描 coloc_input 未解析出任何 rsid->chrom。"
            "coloc_input 的 chrom 列不可信（组织对文件仅为出现顺序编号）。"
            "请先运行 `--stage positions` 生成 results/lead_pos.tsv。")
    if bad:
        raise SystemExit(
            f"[A2] 回退扫描得到的 chrom 取值非法（应为 1-22/X/Y）: {bad[:5]} "
            f"... 共 {len(bad)} 个。coloc_input 的 chrom 列不可信，"
            "请先运行 `--stage positions` 生成 results/lead_pos.tsv。")
    return m

def stage_collect():
    os.makedirs(PANEL, exist_ok=True)
    pairs = collect_pairs()
    targets = set()
    for _, _, _, a, b in pairs:
        targets.add(a)
        targets.add(b)
    print(f"[collect] unique target rsids={len(targets):,}")
    rs2ch = build_rsid_chrom(targets)
    print(f"[collect] rsid->chrom resolved={len(rs2ch):,}/{len(targets):,}")

    recs = []
    for layer, pair, gene, a, b in pairs:
        ca, cb = rs2ch.get(a), rs2ch.get(b)
        chrom = ca if ca == cb else (ca or cb)
        recs.append((layer, pair, gene, a, b, chrom or "NA",
                     "OK" if (ca and cb and ca == cb) else "CHROM_UNKNOWN"))
    po = os.path.join(RES, "lead_ld_pairs.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("layer\tpair\tgene\trsid_a\trsid_b\tchrom\tstatus\tr2\tcovered\n")
        for r in recs:
            fo.write("\t".join(str(x) for x in r) + "\t\t\n")
    print(f"[saved] {po}")

    per = defaultdict(set)
    for r in recs:
        if r[5] in CHROMS:
            per[r[5]].add(r[3])
            per[r[5]].add(r[4])
    for c in CHROMS:
        p = os.path.join(PANEL, f"targets_chr{c}.txt")
        with open(p, "w", encoding="utf-8") as fo:
            fo.write("\n".join(sorted(per[c])) + "\n")
        print(f"  [targets] chr{c}: {len(per[c]):,} rsids -> {p}")

    onpanel = sum(1 for r in recs if r[5] in CHROMS)
    print(f"[collect] pairs on panel chroms {CHROMS}: {onpanel}/{len(recs)} "
          f"({100*onpanel/max(1,len(recs)):.1f}%)")

CHAIN = os.path.join(WORK, "hg38ToHg19.over.chain.gz")

def load_chain(path):
    
    import gzip
    from collections import defaultdict as dd
    blocks = dd(list)
    with gzip.open(path, "rt") as f:
        while True:
            line = f.readline()
            if not line:
                break
            if not line.startswith("chain"):
                continue
            p = line.split()
            t_name, q_strand = p[2], p[9]
            t, q, q_size = int(p[5]), int(p[10]), int(p[8])
            while True:
                l = f.readline()
                if not l or not l.strip():
                    break
                fl = l.split()
                size = int(fl[0])
                dt = int(fl[1]) if len(fl) > 2 else 0
                dq = int(fl[2]) if len(fl) > 2 else 0
                blocks[t_name].append((t, t + size, q, q_size, q_strand))
                t += size + dt
                q += size + dq
    for k in blocks:
        blocks[k].sort()
    return blocks

class Lifter(object):
    def __init__(self, blocks):
        self.b = blocks
        self.ts = {k: [x[0] for x in v] for k, v in blocks.items()}

    def lift(self, chrom, pos1):
        
        key = "chr" + str(chrom)
        lst = self.b.get(key)
        if not lst:
            return None
        pos0 = int(pos1) - 1
        ts = self.ts[key]
        i = bisect.bisect_right(ts, pos0) - 1
        if i < 0:
            return None
        s, e, q, q_size, strand = lst[i]
        if s <= pos0 < e:
            off = pos0 - s
            if strand == "+":
                return q + off + 1
            return q_size - q - off
        return None

def scan_rsid_pos(targets):
    
    pos = load_pos()
    if pos:
        m = {rs: pos[rs] for rs in targets if rs in pos}
        print(f"  [pos] 来自 lead_pos.tsv: {len(m):,}/{len(targets):,}")
        return m
    m = {}
    for p in sorted(glob.glob(os.path.join(RES, "coloc_input", "*_coloc_input.tsv"))):
        if "_vs_" in os.path.basename(p):
            continue
        with open(p, encoding="utf-8") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(hdr)}
            ic, ip, ir = ix.get("chrom"), ix.get("pos"), ix.get("rsid")
            if None in (ic, ip, ir):
                continue
            for line in f:
                fl = line.rstrip("\n").split("\t")
                if len(fl) <= max(ic, ip, ir):
                    continue
                rs = fl[ir]
                if rs in targets and rs not in m:
                    m[rs] = (norm_chrom(fl[ic]), fl[ip])
    if not m:
        raise SystemExit(
            "[A2] lead_pos.tsv 缺失，且回退扫描未解析出任何 rsid->(chrom,pos)。"
            "coloc_input 的 chrom 列不可信（组织对文件仅为出现顺序编号）。"
            "请先运行 `--stage positions` 生成 results/lead_pos.tsv。")
    bad = sorted({(rs, c) for rs, (c, pv) in m.items()
                  if not valid_chrom(c) or not str(pv).strip().isdigit()})
    if bad:
        raise SystemExit(
            f"[A2] 回退扫描得到非法坐标（chrom 应为 1-22/X/Y，pos 应为正整数）: "
            f"{bad[:5]} ... 共 {len(bad)} 个。请先运行 `--stage positions` "
            "生成 results/lead_pos.tsv。")
    return m

def stage_liftover(outdir=None):
    
    od = outdir or RES
    pool = outdir or PANEL
    os.makedirs(pool, exist_ok=True)
    require(CHAIN, "hg38->hg19 chain 文件")
    rows = rd(os.path.join(RES, "lead_ld_pairs.tsv"))
    targets = set()
    for r in rows:
        targets.add(r["rsid_a"])
        targets.add(r["rsid_b"])
    print(f"[liftover] target rsids={len(targets):,}")
    pos38 = scan_rsid_pos(targets)
    print(f"[liftover] pos38 resolved={len(pos38):,}")
    lf = Lifter(load_chain(CHAIN))

    p19 = {}
    for rs, (ch, p38) in pos38.items():
        v = lf.lift(ch, p38)
        if v is not None:
            p19[rs] = (ch, v)
    print(f"[liftover] lifted to hg19={len(p19):,}/{len(pos38):,}")

    per = defaultdict(set)
    out = []
    for r in rows:
        a, b = r["rsid_a"], r["rsid_b"]
        ca, cb = p19.get(a), p19.get(b)
        if ca and cb and ca[0] == cb[0]:
            ch = ca[0]
            out.append((r["layer"], r["pair"], r["gene"], a, b, ch,
                        ca[1], cb[1], "OK"))
            per[ch].add(f"{ch}:{ca[1]}")
            per[ch].add(f"{ch}:{cb[1]}")
        else:
            out.append((r["layer"], r["pair"], r["gene"], a, b,
                        "NA", "", "", "LIFT_FAIL"))
    po = os.path.join(od, "lead_ld_pairs.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("layer\tpair\tgene\trsid_a\trsid_b\tchrom\tpos19_a\tpos19_b\tstatus\tr2\n")
        for r in out:
            fo.write("\t".join(str(x) for x in r) + "\t\n")
    print(f"[saved] {po}")
    for c in sorted(per):
        p = os.path.join(pool, f"ids_chr{c}.txt")
        with open(p, "w", encoding="utf-8") as fo:
            fo.write("\n".join(sorted(per[c])) + "\n")
        print(f"  [ids] chr{c}: {len(per[c]):,} -> {p}")
    okc = sum(1 for r in out if r[8] == "OK")
    print(f"[liftover] pairs usable (lifted, same chrom)={okc}/{len(out)}")

def stage_summarize(r2dir=PANEL, outdir=None):
    od = outdir or RES
    rows = rd(os.path.join(od, "lead_ld_pairs.tsv"))
    r2map = {}
    for p in glob.glob(os.path.join(r2dir, "*.vcor")) + glob.glob(os.path.join(r2dir, "*.ld")):
        try:
            with open(p, encoding="utf-8") as f:
                hdr = f.readline().lstrip("#").rstrip("\n").split()
                ia = [i for i, c in enumerate(hdr) if c in ("ID_A", "SNP_A")]
                ib = [i for i, c in enumerate(hdr) if c in ("ID_B", "SNP_B")]
                ir = [i for i, c in enumerate(hdr) if "R2" in c.upper()]
                if not (ia and ib and ir):
                    continue
                ia, ib, ir = ia[0], ib[0], ir[0]
                n = 0
                for line in f:
                    fl = line.split()
                    if len(fl) <= max(ia, ib, ir):
                        continue
                    r2map[(fl[ia], fl[ib])] = float(fl[ir])
                    r2map[(fl[ib], fl[ia])] = float(fl[ir])
                    n += 1
            print(f"  [r2] {os.path.basename(p)}: {n:,} pairs")
        except Exception as e:
            print(f"  [r2-skip] {p}: {e}")

    po = os.path.join(od, "lead_ld_pairs.tsv")
    stats = defaultdict(list)
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("layer\tpair\tgene\trsid_a\trsid_b\tchrom\tpos19_a\tpos19_b\tstatus\tr2\n")
        for r in rows:
            if r["status"] in ("OK", "NOT_IN_PANEL") and r.get("pos19_a"):
                r["status"] = "OK"
                ka = f"{r['chrom']}:{r['pos19_a']}"
                kb = f"{r['chrom']}:{r['pos19_b']}"
                v = r2map.get((ka, kb))
                if v is None:
                    r["status"] = "NOT_IN_PANEL"
                else:
                    stats[r["layer"]].append(v)
                    r["r2"] = f"{v:.6g}"
            fo.write("\t".join(str(r[k]) for k in
                     ["layer", "pair", "gene", "rsid_a", "rsid_b", "chrom",
                      "pos19_a", "pos19_b", "status", "r2"]) + "\n")
    print(f"[saved] {po}")

    so = os.path.join(od, "lead_ld_summary.tsv")
    with open(so, "w", encoding="utf-8") as fo:
        fo.write("layer\tn_pairs_on_panel\tn_with_r2\tpct_r2_lt_0.1\tpct_r2_lt_0.2\t"
                 "median_r2\tq25_r2\tq75_r2\tpct_r2_gt_0.5\n")
        for layer in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
            v = sorted(stats.get(layer, []))
            if not v:
                print(f"  {layer}: no r2")
                continue
            n = len(v)
            def q(x):
                return v[min(n - 1, int(n * x))]
            row = (layer, n, n, sum(1 for x in v if x < 0.1) / n,
                   sum(1 for x in v if x < 0.2) / n, v[n // 2], q(0.25), q(0.75),
                   sum(1 for x in v if x > 0.5) / n)
            fo.write("\t".join(str(round(x, 6)) if isinstance(x, float) else str(x) for x in row) + "\n")
            print(f"  {layer:24} n={n:5}  r2<0.1={100*row[3]:5.1f}%  "
                  f"median={row[5]:.3f}  q25={row[6]:.3f}  q75={row[7]:.3f}")
    print(f"[saved] {so}")

def _main_pp(r):
    
    v = {}
    for k in ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]:
        try:
            v[k] = float(r[k])
        except Exception:
            v[k] = 0.0
    m = max(v.values())
    for k in ["PP.H4", "PP.H3", "PP.H2", "PP.H1", "PP.H0"]:
        if v[k] == m:
            return k.replace("PP.", "")
    return "?"

def _coloc_pp(path, keyfn):
    d = {}
    for r in rd(path):
        if r.get("note") != "ok":
            continue
        try:
            if float(r["nsnps"]) < MIN_SNPS:
                continue
        except Exception:
            continue
        d[keyfn(r)] = _main_pp(r)
    return d

def stage_stratify(r2dir=PANEL, outdir=None):
    od = outdir or RES
    rows = rd(os.path.join(od, "lead_ld_pairs.tsv"))
    pp = {}
    for tag in PAIRS + PAIRS_BLOOD:
        p = os.path.join(RES, "coloc_out", f"{tag}_coloc.tsv")
        if os.path.exists(p):
            pp[tag] = _coloc_pp(p, lambda r: r["gene"])
    enr = _coloc_pp(os.path.join(RES, "coloc_out", "all_organs_coloc_blood.tsv"),
                    lambda r: (r["organ"], r["ensg"]))

    def lookup(layer, pair, gene):
        if layer == "blood-tissue(enriched)":
            return enr.get((pair.replace("blood_vs_", ""), gene))
        return pp.get(pair, {}).get(gene)

    def binof(x):
        return "<0.1" if x < 0.1 else ("0.1-0.5" if x < 0.5 else ">=0.5")

    agg = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    outp = os.path.join(od, "lead_ld_coloc_pairs.tsv")
    with open(outp, "w", encoding="utf-8") as fo:
        fo.write("layer\tpair\tgene\trsid_a\trsid_b\tr2\tld_bin\tmain_pp\tnsnps_ok\n")
        for r in rows:
            if r["status"] != "OK" or not r["r2"]:
                continue
            v = float(r["r2"])
            mp = lookup(r["layer"], r["pair"], r["gene"])
            if mp is None:
                continue
            b = binof(v)
            a = agg[r["layer"]][b]
            a[0] += 1
            if mp == "H3":
                a[1] += 1
            elif mp == "H4":
                a[2] += 1
            a = agg[r["layer"]]["ALL"]
            a[0] += 1
            if mp == "H3":
                a[1] += 1
            elif mp == "H4":
                a[2] += 1
            fo.write(f"{r['layer']}\t{r['pair']}\t{r['gene']}\t{r['rsid_a']}\t{r['rsid_b']}\t"
                     f"{v:.6g}\t{b}\t{mp}\tYES\n")
    print(f"[saved] {outp}")

    so = os.path.join(od, "lead_ld_coloc_crosstab.tsv")
    with open(so, "w", encoding="utf-8") as fo:
        fo.write("layer\tld_bin\tn\tpct_H3\tpct_H4\n")
        for layer in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
            for b in ["ALL", "<0.1", "0.1-0.5", ">=0.5"]:
                a = agg.get(layer, {}).get(b)
                if not a or a[0] == 0:
                    continue
                n, h3, h4 = a
                fo.write(f"{layer}\t{b}\t{n}\t{h3/n:.6g}\t{h4/n:.6g}\n")
                print(f"  {layer:24} r2{b:8} n={n:5}  H3={100*h3/n:5.1f}%  H4={100*h4/n:5.1f}%")
    print(f"[saved] {so}")

    def fisher2(a, b, c, d):
        from math import comb
        n = a + b + c + d
        r1, c1 = a + b, a + c
        def p(x):
            return comb(r1, x) * comb(n - r1, c1 - x) / comb(n, c1)
        lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
        p0 = p(a)
        return min(1.0, sum(p(x) for x in range(lo, hi + 1) if p(x) <= p0 * (1 + 1e-9)))

    def cat_trend(bins):
        import math
        N = sum(n for n, _ in bins)
        R = sum(h for _, h in bins)
        if N == 0 or R == 0 or R == N:
            return float("nan"), float("nan")
        x = list(range(len(bins)))
        sx = sum(ni * xi for (ni, _), xi in zip(bins, x))
        T = sum(xi * (hi - ni * R / N) for (ni, hi), xi in zip(bins, x))
        V = (R / N) * (1 - R / N) * (N * sum(ni * xi * xi for (ni, _), xi in zip(bins, x)) - sx * sx) / (N - 1)
        if V <= 0:
            return float("nan"), float("nan")
        z = T / math.sqrt(V)
        return z, math.erfc(abs(z) / math.sqrt(2))

    to = os.path.join(od, "lead_ld_coloc_tests.tsv")
    with open(to, "w", encoding="utf-8") as fo:
        fo.write("layer\tn_lowLD_H3\tn_lowLD\tn_highLD_H3\tn_highLD\tfisher_p\t"
                 "trend_z\ttrend_p\n")
        for layer in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
            lo = agg.get(layer, {}).get("<0.1")
            hi = agg.get(layer, {}).get(">=0.5")
            if not lo or not hi:
                continue
            p = fisher2(lo[1], lo[0] - lo[1], hi[1], hi[0] - hi[1])
            bins = [(agg[layer][b][0], agg[layer][b][1])
                    for b in ["<0.1", "0.1-0.5", ">=0.5"] if b in agg[layer]]
            z, tp = cat_trend(bins)
            fo.write(f"{layer}\t{lo[1]}\t{lo[0]}\t{hi[1]}\t{hi[0]}\t{p:.4g}\t{z:.4g}\t{tp:.4g}\n")
            print(f"  {layer:24} Fisher p={p:.3g}  trend z={z:.2f} p={tp:.3g}")
    print(f"[saved] {to}")

DATA = _paths.DATA
ORGAN_PARQ = {"kidney": "QTD000261", "colon": "QTD000226",
              "esophagus": "QTD000241", "atrium": "QTD000251",
              "blood": "QTD000356"}
POSFILE = os.path.join(RES, "lead_pos.tsv")
CHROM_LEN = {str(i): n for i, n in enumerate(
    [248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
     145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718,
     101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983,
     50818468, 156040895, 57227415], start=1)}

def _target_rsids():
    t = set()
    p = os.path.join(RES, "lead_ld_pairs.tsv")
    if os.path.exists(p):
        for r in rd(p):
            for k in ("rsid_a", "rsid_b"):
                if is_rsid(r.get(k, "")):
                    t.add(r[k])
    for f in ["gtexv10_blood_leads.tsv"] + [f"gtexv10_{o}_leads.tsv" for o in ORGANS]:
        q = os.path.join(RES, f)
        if os.path.exists(q):
            for r in rd(q):
                if is_rsid(r.get("rsid", "")):
                    t.add(r["rsid"])
    return t

def stage_positions():
    
    import pyarrow as pa
    import pyarrow.parquet as pq
    import pyarrow.compute as pc
    targets = _target_rsids()
    print(f"[positions] target rsids={len(targets):,}")
    vset = pa.array(sorted(targets))
    hits = defaultdict(set)
    for organ, qtd in ORGAN_PARQ.items():
        p = os.path.join(DATA, f"{qtd}.cc.parquet")
        if not os.path.exists(p):
            print(f"  [skip] {organ}: {qtd} 缺失")
            continue
        pf = pq.ParquetFile(p)
        n = 0
        for b in pf.iter_batches(batch_size=2_000_000,
                                 columns=["rsid", "chromosome", "position"]):
            idx = pc.indices_nonzero(pc.is_in(b.column("rsid"), value_set=vset)).to_pylist()
            if not idx:
                continue
            ch = b.column("chromosome").to_pylist()
            po = b.column("position").to_pylist()
            rl = b.column("rsid").to_pylist()
            for i in idx:
                hits[rl[i]].add((norm_chrom(ch[i]), int(po[i])))
            n += len(idx)
        print(f"  [positions] {organ} ({qtd}): hits={n:,}")

    nsingle = nmulti = nbad = 0
    with open(POSFILE, "w", encoding="utf-8") as fo:
        fo.write("rsid\tchrom\tpos\tn_candidates\n")
        for rs, s in sorted(hits.items()):
            good = [(c, p) for (c, p) in s
                    if CHROM_LEN.get(c) and 1 <= p <= CHROM_LEN[c]]
            bad = len(s) - len(good)
            if bad:
                nbad += 1
            if not good:
                continue
            if len(s) == 1:
                nsingle += 1
            else:
                nmulti += 1
            c, p = sorted(good)[0]
            fo.write(f"{rs}\t{c}\t{p}\t{len(s)}\n")
    print(f"[positions] resolved={nsingle+nmulti:,}/{len(targets):,}  "
          f"single={nsingle:,} multi={nmulti:,}  with_out_of_range={nbad:,}")
    print(f"[saved] {POSFILE}")

def load_pos():
    
    d = {}
    if os.path.exists(POSFILE):
        for r in rd(POSFILE):
            d[r["rsid"]] = (r["chrom"], str(r["pos"]))
    return d

def stage_ranges(outdir=None):
    
    od = outdir or RES
    pool = outdir or PANEL
    os.makedirs(pool, exist_ok=True)
    rows = rd(os.path.join(od, "lead_ld_pairs.tsv"))
    per = defaultdict(set)
    for r in rows:
        if r.get("status") not in ("OK", "NOT_IN_PANEL"):
            continue
        if not (r.get("pos19_a") and r.get("pos19_b") and r.get("chrom")):
            continue
        c = r["chrom"]
        per[c].add(int(r["pos19_a"]))
        per[c].add(int(r["pos19_b"]))
    for c in sorted(per):
        p1 = os.path.join(pool, f"ids_chr{c}.txt")
        p2 = os.path.join(pool, f"ranges_chr{c}.txt")
        with open(p1, "w", encoding="utf-8") as fo:
            fo.write("\n".join(f"{c}:{x}" for x in sorted(per[c])) + "\n")
        with open(p2, "w", encoding="utf-8") as fo:
            fo.write("\n".join(f"{c} {x} {x}" for x in sorted(per[c])) + "\n")
        print(f"  [ranges] chr{c}: {len(per[c]):,} positions -> {p1}, {p2}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["positions", "collect", "liftover",
                                        "ranges", "summarize", "stratify"],
                    default="collect")
    ap.add_argument("--r2dir", default=PANEL)
    ap.add_argument("--outdir", default=None,
                    help="把本阶段输出写到该目录（默认保持现有 results/ 路径）；"
                         "liftover/ranges/summarize/stratify 共用")
    a = ap.parse_args()
    if a.stage == "positions":
        stage_positions()
    elif a.stage == "ranges":
        stage_ranges(a.outdir)
    elif a.stage == "summarize":
        stage_summarize(a.r2dir, a.outdir)
    elif a.stage == "stratify":
        stage_stratify(a.r2dir, a.outdir)
    elif a.stage == "liftover":
        stage_liftover(a.outdir)
    else:
        stage_collect()

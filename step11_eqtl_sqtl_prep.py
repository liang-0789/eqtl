# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, time
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
COLS = ["molecular_trait_id", "gene_id", "chromosome", "position", "ref", "alt",
        "variant", "rsid", "maf", "beta", "se", "an", "pvalue"]

def gene_intron_map(lc_path):
    
    pf = pq.ParquetFile(lc_path)
    best = {}
    t0 = time.time()
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=["gene_id", "molecular_trait_id", "pvalue"])
        d = t.to_pydict()
        for g, mt, pv in zip(d["gene_id"], d["molecular_trait_id"], d["pvalue"]):
            if pv is None:
                continue
            cur = best.get(g)
            if cur is None or pv < cur[1]:
                best[g] = (mt, pv)
    print(f"  [intron] genes={len(best):,} ({time.time()-t0:.0f}s)", flush=True)
    return best

def scan(path, want_trait=None, want_gene=None, key_mode="gene"):
    
    pf = pq.ParquetFile(path)
    cols = [c for c in COLS if c in pf.schema_arrow.names]
    vs_t = pa.array(sorted(want_trait)) if want_trait else None
    vs_g = pa.array(sorted(want_gene)) if want_gene else None
    acc = {}
    t0 = time.time()
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        if t.num_rows == 0:
            continue
        if vs_t is not None and "molecular_trait_id" in t.column_names:
            t = t.filter(pc.is_in(t.column("molecular_trait_id"), value_set=vs_t))
        if t.num_rows and vs_g is not None and "gene_id" in t.column_names:
            t = t.filter(pc.is_in(t.column("gene_id"), value_set=vs_g))
        if t.num_rows == 0:
            continue
        d = t.to_pydict()
        ch, po = d["chromosome"], d["position"]
        rf, al, be, se, mf, an = d["ref"], d["alt"], d["beta"], d["se"], d["maf"], d["an"]
        gs = d["gene_id"]
        for j in range(len(gs)):
            g = gs[j]
            gd = acc.get(g)
            if gd is None:
                gd = {}
                acc[g] = gd
            gd[(ch[j], po[j])] = (rf[j], al[j], be[j], se[j], mf[j], an[j])
    n = sum(len(v) for v in acc.values())
    print(f"  [scan] {os.path.basename(path)}: genes={len(acc):,} rows={n:,} ({time.time()-t0:.0f}s)", flush=True)
    return acc

def main():
    ge_path, lc_path, organ = sys.argv[1], sys.argv[2], sys.argv[3]
    maxg = int(sys.argv[4]) if len(sys.argv) > 4 else 0

    print(f"[prep] organ={organ}", flush=True)
    bmap = gene_intron_map(lc_path)
    genes = sorted(bmap)
    if maxg:
        genes = genes[:maxg]
    print(f"  target genes = {len(genes):,}", flush=True)

    sq = scan(lc_path, want_trait={bmap[g][0] for g in genes}, want_gene=set(genes))
    eq = scan(ge_path, want_gene=set(genes))

    os.makedirs(os.path.join(RES, "coloc_input"), exist_ok=True)
    out = os.path.join(RES, "coloc_input", f"{organ}_eqtl_sqtl_input.tsv")
    n_pair = 0
    with open(out, "w", encoding="utf-8") as f:
        f.write("snp\tgene\tensg\ttissue\tchrom\tpos\tref\talt\trsid\t"
                "maf_t\tbeta_t\tse_t\tN_t\tmaf_b\tbeta_b\tse_b\tN_b\tsign_disc\n")
        for g in genes:
            e = eq.get(g)
            s = sq.get(g)
            if not e or not s:
                continue
            for key, ev in e.items():
                sv = s.get(key)
                if sv is None:
                    continue
                if ev[0] == sv[0] and ev[1] == sv[1]:
                    sg = 1
                elif ev[0] == sv[1] and ev[1] == sv[0]:
                    sg = -1
                else:
                    continue
                n_pair += 1
                ne = (ev[5] / 2.0) if ev[5] else float("nan")
                ns = (sv[5] / 2.0) if sv[5] else float("nan")
                snp = f"{key[0]}_{key[1]}_{ev[0]}_{ev[1]}"
                f.write(f"{snp}\t{g}\t{g}\t{organ}\t{key[0]}\t{key[1]}\t{ev[0]}\t{ev[1]}\t.\t"
                        f"{ev[4]:.6g}\t{ev[2]:.6g}\t{ev[3]:.6g}\t{ne:.6g}\t"
                        f"{sv[4]:.6g}\t{sv[2]*sg:.6g}\t{sv[3]:.6g}\t{ns:.6g}\tFalse\n")
    print(f"[saved] {out}  paired_variants={n_pair:,}  genes={len(genes):,}", flush=True)

if __name__ == "__main__":
    main()

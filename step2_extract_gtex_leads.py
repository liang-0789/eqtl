# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, time
import numpy as np
import pyarrow.parquet as pq

sys.stdout.reconfigure(encoding="utf-8")

_DEF_PATH = os.path.join(_paths.DATA, "QTD000261.all.parquet")
_DEF_OUT = os.path.join(_paths.RES, "gtexv10_kidney_leads.tsv")
PATH = sys.argv[1] if len(sys.argv) > 1 else _DEF_PATH
OUT = sys.argv[2] if len(sys.argv) > 2 else _DEF_OUT
COLS = ["gene_id", "rsid", "beta", "se", "pvalue", "maf", "median_tpm", "ref", "alt"]

_avail = set(pq.ParquetFile(PATH).schema_arrow.names)
COLS = [c for c in COLS if c in _avail]
print(f"using columns: {COLS}", flush=True)

pf = pq.ParquetFile(PATH)
nrg = pf.metadata.num_row_groups
print(f"row_groups={nrg}  num_rows={pf.metadata.num_rows:,}", flush=True)

best = {}
t0 = time.time()
for i in range(nrg):
    t = pf.read_row_group(i, columns=COLS)
    gid = t.column("gene_id").to_numpy(zero_copy_only=False)
    pv = t.column("pvalue").to_numpy()
    if len(gid) == 0:
        continue
    order = np.lexsort((pv, gid))
    gs = gid[order]
    first = np.ones(len(gs), dtype=bool)
    first[1:] = gs[1:] != gs[:-1]
    idx = order[first]
    rsid = t.column("rsid").to_numpy(zero_copy_only=False)
    beta = t.column("beta").to_numpy()
    se = t.column("se").to_numpy()
    maf = t.column("maf").to_numpy() if "maf" in COLS else np.zeros(len(gid))
    tpm = t.column("median_tpm").to_numpy() if "median_tpm" in COLS else np.zeros(len(gid))
    ref = t.column("ref").to_numpy(zero_copy_only=False) if "ref" in COLS else np.array([""] * len(gid))
    alt = t.column("alt").to_numpy(zero_copy_only=False) if "alt" in COLS else np.array([""] * len(gid))
    for j in idx:
        g = gid[j]
        p = pv[j]
        cur = best.get(g)
        if cur is None or p < cur[0]:
            best[g] = [float(p), rsid[j], float(beta[j]), float(se[j]), float(maf[j]), float(tpm[j]), ref[j], alt[j]]
    if (i + 1) % 100 == 0 or i == nrg - 1:
        el = time.time() - t0
        print(f"  rg {i+1}/{nrg}  genes_so_far={len(best):,}  elapsed={el/60:.1f}min", flush=True)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", encoding="utf-8") as f:
    f.write("gene_id\trsid\tpvalue\tbeta\tse\tmaf\tmedian_tpm\tref\talt\n")
    for g, v in best.items():
        f.write(f"{g}\t{v[1]}\t{v[0]:.6g}\t{v[2]:.6g}\t{v[3]:.6g}\t{v[4]:.6g}\t{v[5]:.6g}\t{v[6]}\t{v[7]}\n")
print(f"\n[done] genes={len(best):,}  -> {OUT}")
print(f"elapsed={(time.time()-t0)/60:.1f} min")

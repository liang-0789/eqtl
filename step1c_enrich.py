# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, math
import numpy as np
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
GMT_DIR = os.path.join(_paths.DKD, "gmt")
CAL = os.path.join(RES, "step1_calibration.tsv")

sets, bg = {}, []
with open(CAL, encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    disc_all, disc_sig = [], []
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["sign_discordant"]: continue
        gene = fl[ix["gene"]].strip()
        if not gene: continue
        bg.append(gene)
        is_disc = fl[ix["sign_discordant"]].strip().lower() in ("true", "1", "yes")
        if is_disc:
            disc_all.append(gene)
            try:
                if float(fl[ix["q_diff"]]) < 0.05:
                    disc_sig.append(gene)
            except Exception:
                pass

print(f"background genes        : {len(bg)}")
print(f"discordant (all)        : {len(disc_all)}")
print(f"discordant (FDR<0.05)   : {len(disc_sig)}")

bgset = set(bg)
def load_gmt(p):
    out = []
    with open(p, encoding="utf-8", errors="replace") as f:
        for line in f:
            p_ = line.rstrip("\n").split("\t")
            if len(p_) < 3: continue
            genes = {g.strip().upper() for g in p_[2:] if g.strip()}
            inter = genes & {g.upper() for g in bgset}
            if len(inter) >= 5:
                out.append((p_[0], inter))
    return out

def enrich(geneset, label):
    G = {g.upper() for g in geneset}
    N, n = len(bgset), len(G)
    rows = []
    for gmt in sorted(os.listdir(GMT_DIR)):
        if not gmt.endswith(".gmt"): continue
        for name, genes in load_gmt(os.path.join(GMT_DIR, gmt)):
            K = len(genes)
            k = len(genes & G)
            if k < 2: continue
            p = stats.hypergeom.sf(k - 1, N, K, n)
            rows.append((label, gmt.replace(".gmt", ""), name, k, K, p))
    return rows

allrows = enrich(disc_all, "DISC_ALL") + enrich(disc_sig, "DISC_STRICT")
ps = np.array([r[5] for r in allrows])
order = np.argsort(ps); n = len(ps)
q = ps[order] * n / (np.arange(n) + 1)
q = np.minimum.accumulate(q[::-1])[::-1]
qout = np.empty(n); qout[order] = np.clip(q, 0, 1)

po = os.path.join(RES, "step1c_enrichment.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("gene_set\tdb\tterm\thits\tset_size\tp\tq\n")
    for r, qq in zip(allrows, qout):
        fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]:.3e}\t{qq:.3e}\n")

print("\n-- top 20 (by q) --")
for r, qq in sorted(zip(allrows, qout), key=lambda x: x[1])[:20]:
    print(f"  q={qq:.2e}  p={r[5]:.2e}  hits={r[3]}/{r[4]:<5} [{r[0]}] {r[2][:58]}")
print(f"\n[saved] {po}")

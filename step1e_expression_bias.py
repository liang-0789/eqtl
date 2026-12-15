# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip, os, sys
import numpy as np
from scipy.io import mmread
from scipy import sparse
from scipy.stats import mannwhitneyu

sys.stdout.reconfigure(encoding="utf-8")
DATA = os.path.join(_paths.DKD, "kpmp_snrnaseq")
RES = _paths.RES

disc, bg = [], []
with open(os.path.join(RES, "step1_calibration.tsv"), encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["sign_discordant"]: continue
        g = fl[ix["gene"]].strip().upper()
        if not g: continue
        bg.append(g)
        if fl[ix["sign_discordant"]].strip().lower() in ("true", "1", "yes"): disc.append(g)
DSET = set(disc)
BG_ONLY = sorted(set(bg) - DSET)

dp = os.path.join(DATA, "30-11095_DKD_snrna")
with gzip.open(os.path.join(dp, "features.tsv.gz"), "rt") as f:
    syms = np.array([(l.rstrip("\n").split("\t")[1] if len(l.split("\t")) > 1 else l.split("\t")[0]) for l in f])
with gzip.open(os.path.join(dp, "matrix.mtx.gz"), "rt") as f:
    M = sparse.csr_matrix(mmread(f))
lib = np.asarray(M.sum(axis=0)).flatten(); lib[lib == 0] = 1
X = M.multiply(1.0 / lib[None, :]).multiply(1e4).tocsr()
X.data = np.log1p(X.data)

sym2idx = {}
for i, s in enumerate(syms): sym2idx.setdefault(s, i)
di = [sym2idx[g] for g in disc if g in sym2idx]
bi = [sym2idx[g] for g in BG_ONLY if g in sym2idx]

d_mean = np.asarray(X[di, :].mean(axis=1)).flatten()
b_mean = np.asarray(X[bi, :].mean(axis=1)).flatten()
d_det  = np.asarray((X[di, :] > 0).mean(axis=1)).flatten()
b_det  = np.asarray((X[bi, :] > 0).mean(axis=1)).flatten()

print(f"sample 30-11095, nuclei={X.shape[1]}")
print(f"matched: discordant={len(di)}  background={len(bi)}")
print(f"\nmean expr  disc: {d_mean.mean():.4f} (median {np.median(d_mean):.4f})")
print(f"mean expr  bg  : {b_mean.mean():.4f} (median {np.median(b_mean):.4f})")
print(f"detect rate disc: {d_det.mean():.4f}   bg: {b_det.mean():.4f}")
print(f"\nMWU mean-expr  disc<bg p = {mannwhitneyu(d_mean, b_mean, alternative='less').pvalue:.3e}")
print(f"MWU detect-rate disc<bg p = {mannwhitneyu(d_det, b_det, alternative='less').pvalue:.3e}")
print(f"\nquantiles of mean expr (disc): 10%={np.quantile(d_mean,.1):.3f} 50%={np.quantile(d_mean,.5):.3f} 90%={np.quantile(d_mean,.9):.3f}")
print(f"quantiles of mean expr (bg)  : 10%={np.quantile(b_mean,.1):.3f} 50%={np.quantile(b_mean,.5):.3f} 90%={np.quantile(b_mean,.9):.3f}")

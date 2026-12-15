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

BASE = _paths.DKD_ROOT
DATA = os.path.join(BASE, "data", "kpmp_snrnaseq")
RES = _paths.RES

SAMPLES = [
    ("28-12579_DKD_snrna", "28-12579", "late"),
    ("28-12546_DKD_snrna", "28-12546", "late"),
    ("30-11095_DKD_snrna", "30-11095", "mid"),
    ("27-10104_DKD_snrna", "27-10104", "early"),
    ("27-10089_DKD_snrna", "27-10089", "early"),
]

MARKERS = {
    "PODO": ["NPHS1", "NPHS2", "PODXL", "WT1", "SYNPO"],
    "PT": ["SLC34A1", "LRP2", "CUBN", "SLC22A6", "SLC22A8", "ALDOB", "GATM"],
    "TAL": ["SLC12A1", "UMOD", "KCNJ1", "CASR"],
    "DCT": ["SLC12A3", "CALB1", "PVALB", "TRPM6"],
    "CD_PC": ["AQP2", "AVPR2", "SCNN1G", "HSD11B2"],
    "CD_IC": ["ATP6V1G3", "ATP6V0D2", "SLC4A1", "SLC26A4"],
    "ENDO": ["PECAM1", "CDH5", "VWF", "EMCN", "FLT1"],
    "MES_SMC": ["PDGFRB", "ACTA2", "MYH11", "RGS5", "TAGLN"],
    "FIB": ["PDGFRA", "COL1A1", "COL1A2", "DCN", "LUM"],
    "IMMUNE": ["PTPRC", "CD3E", "CD3D", "MS4A1", "CD68", "LYZ", "NKG7", "IL7R"],
}

def read_mtx(dirpath):
    with gzip.open(os.path.join(dirpath, "features.tsv.gz"), "rt") as f:
        feats = [l.rstrip("\n").split("\t") for l in f]
    symbols = [x[1] if len(x) > 1 else x[0] for x in feats]
    with gzip.open(os.path.join(dirpath, "barcodes.tsv.gz"), "rt") as f:
        barcodes = [l.strip() for l in f]
    with gzip.open(os.path.join(dirpath, "matrix.mtx.gz"), "rt") as f:
        M = mmread(f)
    return sparse.csr_matrix(M), np.array(symbols), barcodes

def lognorm(M):
    lib = np.asarray(M.sum(axis=0)).flatten()
    lib[lib == 0] = 1
    X = M.multiply(1.0 / lib[None, :]).multiply(1e4).tocsr()
    X.data = np.log1p(X.data)
    return X

def module_score(X, idxs):
    sub = X[idxs, :].toarray().astype(np.float64)
    z = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, keepdims=True) + 1e-10)
    return z

disc, bg = [], []
with open(os.path.join(RES, "step1_calibration.tsv"), encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["sign_discordant"]: continue
        g = fl[ix["gene"]].strip().upper()
        if not g: continue
        bg.append(g)
        if fl[ix["sign_discordant"]].strip().lower() in ("true", "1", "yes"):
            disc.append(g)

DISC = sorted(set(disc))
DSET = set(DISC)
BG_ONLY = sorted(set(bg) - DSET)
print(f"discordant genes = {len(DISC)}   background-only = {len(BG_ONLY)}")

rows = []
for dname, redcap, stage in SAMPLES:
    dp = os.path.join(DATA, dname)
    if not os.path.isdir(dp):
        print(f"[skip] {redcap}: dir missing"); continue
    M, syms, bcs = read_mtx(dp)
    X = lognorm(M)
    sym2idx = {}
    for i, s in enumerate(syms):
        sym2idx.setdefault(s, i)

    ct_scores, used = {}, {}
    for ct, genes in MARKERS.items():
        gi = [sym2idx[g] for g in genes if g in sym2idx]
        if len(gi) < 2: continue
        ct_scores[ct] = module_score(X, gi).mean(axis=0)
        used[ct] = len(gi)
    cts = list(ct_scores.keys())
    S = np.vstack([ct_scores[c] for c in cts])
    amax = S.argmax(axis=0); smax = S.max(axis=0)
    assign = np.array([cts[a] if smax[j] >= 0 else "ambiguous" for j, a in enumerate(amax)])

    di = [sym2idx[g] for g in DISC if g in sym2idx]
    bi = [sym2idx[g] for g in BG_ONLY if g in sym2idx]
    d_z = module_score(X, di).mean(axis=0) if di else np.zeros(X.shape[1])
    b_z = module_score(X, bi).mean(axis=0) if bi else np.zeros(X.shape[1])
    print(f"[{redcap}] nuclei={X.shape[1]}, disc_hit={len(di)}, bg_hit={len(bi)}")

    for ct in cts + ["ambiguous"]:
        m = assign == ct
        if m.sum() < 10: continue
        p = 1.0
        try:
            p = float(mannwhitneyu(d_z[m], b_z[m], alternative="greater").pvalue)
        except Exception:
            pass
        rows.append((redcap, stage, ct, int(m.sum()),
                     float(d_z[m].mean()), float(b_z[m].mean()),
                     float(d_z[m].mean() - b_z[m].mean()), p))

po = os.path.join(RES, "step1d_kpmp_celltype.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("sample\tstage\tcell_type\tn\tdisc_z\tbg_z\tz_diff\tp_one_sided\n")
    for r in rows:
        fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.4f}\t{r[5]:.4f}\t{r[6]:.4f}\t{r[7]:.3e}\n")

print("\n=== 细胞型汇总（跨 5 样本，disc_z - bg_z 均值） ===")
from collections import defaultdict
agg = defaultdict(list)
for r in rows:
    agg[r[2]].append(r[6])
print(f"{'cell_type':<12}{'n_samples':>10}{'mean_z_diff':>14}{'max_z_diff':>12}")
for ct, vals in sorted(agg.items(), key=lambda kv: -np.mean(kv[1])):
    print(f"{ct:<12}{len(vals):>10}{np.mean(vals):>14.4f}{np.max(vals):>12.4f}")
print(f"\n[saved] {po}")

# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv
import numpy as np
import scipy.sparse as sp
import anndata as ad
from scipy.stats import mannwhitneyu

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def h3_targets(organ):
    
    tgt = set()
    p = os.path.join(RES, "coloc_out", f"{organ}_coloc_blood.tsv")
    for r in rd(p):
        v = {k: (gv(r, k) or 0.0) for k in ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]}
        if v["PP.H3"] >= max(v.values()) and r["ensg"]:
            tgt.add(r["ensg"])
    return tgt

def bh(pv):
    n = len(pv)
    order = np.argsort(pv)
    q = np.array(pv)[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out

def main():
    h5, organ = sys.argv[1], sys.argv[2]
    tgt = h3_targets(organ)
    print(f"[targets] {organ}: H3主导(真组织特异)基因 = {len(tgt)}", flush=True)

    a = ad.read_h5ad(h5)
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    lib = np.asarray(X.sum(axis=1)).ravel()
    lib[lib == 0] = 1
    X = sp.diags(1e4 / lib) @ X
    X.data = np.log1p(X.data)

    ct = a.obs["cell_type"].astype(str).values
    types = sorted(set(ct))
    genes = np.array(a.var.index.astype(str))
    glen = a.var["feature_length"].values if "feature_length" in a.var.columns else None
    print(f"[h5ad] {a.shape}  cell_types={len(types)}", flush=True)

    mean_mat = np.zeros((len(types), len(genes)), dtype=np.float32)
    for i, t in enumerate(types):
        mean_mat[i] = np.asarray(X[(ct == t)].mean(axis=0)).ravel()
    print(f"[mean] 完成", flush=True)

    s = mean_mat.sum(axis=0)
    s[s == 0] = 1
    p_ = mean_mat / s
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = np.where(mean_mat.sum(axis=0) > 0,
                       (1 - p_ * np.log(p_ + 1e-12) / np.log(len(types))).sum(axis=0) / (1 - 1 / len(types)),
                       0.0)

    gi = {g: i for i, g in enumerate(genes)}
    ti = np.array([gi[g] for g in tgt if g in gi])
    mask = np.ones(len(genes), dtype=bool)
    mask[ti] = False
    bi = np.where(mask)[0]
    print(f"[map] 目标命中 {len(ti)}/{len(tgt)}  背景 {len(bi):,}", flush=True)
    if len(ti) < 20:
        print("[abort] 目标集太小")
        return

    out = []
    print(f"\n=== 逐细胞类型 MWU (目标 vs 背景) ===")
    print(f"{'cell_type':32} {'n_target':>8} {'AUC':>7} {'p':>11} {'q(BH)':>11}")
    pvs = []
    for i, t in enumerate(types):
        sc = np.log1p(mean_mat[i])
        u, pv = mannwhitneyu(sc[ti], sc[bi], alternative="two-sided")
        auc = u / (len(ti) * len(bi))
        pvs.append(pv)
        out.append((t, len(ti), auc, pv))
    qs = bh(pvs)
    for (t, n, auc, pv), q in zip(out, qs):
        print(f"{t[:32]:32} {n:>8} {auc:>7.3f} {pv:>11.3g} {q:>11.3g}")
    out = [(t, n, auc, pv, q) for (t, n, auc, pv), q in zip(out, qs)]

    u, pv = mannwhitneyu(tau[ti], tau[bi], alternative="two-sided")
    auc_tau = u / (len(ti) * len(bi))
    print(f"\n[全局 tau 特异性] AUC={auc_tau:.3f}  p={pv:.3g}")
    out.append(("__tau_specificity__", len(ti), auc_tau, pv, pv))

    if glen is not None:
        tl = np.array([float(glen[j]) for j in ti if glen[j] and glen[j] > 0])
        bl = np.array([float(glen[j]) for j in bi if glen[j] and glen[j] > 0])
        if len(tl) and len(bl):
            u, pv = mannwhitneyu(tl, bl, alternative="two-sided")
            print(f"[基因长度] 目标中位={np.median(tl):,.0f} 背景中位={np.median(bl):,.0f} "
                  f"AUC={u/(len(tl)*len(bl)):.3f} p={pv:.3g}")
            out.append(("__gene_length__", len(tl), u / (len(tl) * len(bl)), pv, pv))

    po = os.path.join(RES, f"celltype_enrichment_v2_{organ}.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("cell_type\tn_target\tauc\tp_value\tq_bh\n")
        for r in out:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]:.6g}\t{r[3]:.6g}\t{r[4]:.6g}\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

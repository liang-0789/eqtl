# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv
import numpy as np
import scipy.sparse as sp
import anndata as ad
from scipy.stats import hypergeom

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def is_pal(a, b):
    return {a.upper(), b.upper()} in ({"A", "T"}, {"C", "G"})

def target_genes(organ):
    
    lead = {r["gene_id"]: r for r in rd(os.path.join(RES, f"gtexv10_{organ}_leads.tsv"))}
    tgt, ctl = set(), set()
    for r in rd(os.path.join(RES, f"step3_{organ}_mr.tsv")):
        zb, zt = gv(r, "z_blood"), gv(r, "z_tissue")
        lf = lead.get(r["ensg"])
        if zb is None or zt is None or lf is None:
            continue
        if zb < 10 or zt < 10:
            continue
        if gv(lf, "maf") is None or gv(lf, "maf") < 0.05:
            continue
        if is_pal(lf["ref"], lf["alt"]):
            continue
        if str(r["sign_disc"]).strip().lower() in ("true", "1", "yes"):
            tgt.add(r["ensg"])
        else:
            ctl.add(r["ensg"])
    return tgt, ctl

def main():
    h5, organ = sys.argv[1], sys.argv[2]
    topn = int(sys.argv[3]) if len(sys.argv) > 3 else 500

    tgt, ctl = target_genes(organ)
    print(f"[targets] {organ}: 高置信错位={len(tgt)}  对照={len(ctl)}", flush=True)

    a = ad.read_h5ad(h5)
    print(f"[h5ad] shape={a.shape} cell_types={a.obs['cell_type'].nunique()}", flush=True)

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

    mean_mat = np.zeros((len(types), len(genes)), dtype=np.float32)
    for i, t in enumerate(types):
        m = (ct == t)
        mean_mat[i] = np.asarray(X[m].mean(axis=0)).ravel()
    print(f"[mean] 完成 {len(types)} 个细胞类型", flush=True)

    s = mean_mat.sum(axis=0)
    s[s == 0] = 1
    p = mean_mat / s
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = np.where(mean_mat.sum(axis=0) > 0,
                       (1 - p * np.log(p + 1e-12) / np.log(len(types))).sum(axis=0) / (1 - 1 / len(types)),
                       0.0)

    gi = {g: i for i, g in enumerate(genes)}
    tgt_idx = [gi[g] for g in tgt if g in gi]
    ctl_idx = [gi[g] for g in ctl if g in gi]
    print(f"[map] 目标集命中 {len(tgt_idx)}/{len(tgt)}  对照 {len(ctl_idx)}/{len(ctl)}", flush=True)

    out = []
    M = len(genes)
    N = len(tgt_idx)
    print(f"\n=== 逐细胞类型富集 (topN={topn}) ===")
    print(f"{'cell_type':34} {'topN中目标数':>12} {'期望':>7} {'富集倍数':>9} {'p':>10}")
    tgt_set = set(tgt_idx)
    for i, t in enumerate(types):
        order = np.argsort(-tau)
        top = order[:topn]
        k = sum(1 for j in top if j in tgt_set)
        exp = topn * N / M
        pv = hypergeom.sf(k - 1, M, N, topn)
        fold = k / exp if exp > 0 else float("nan")
        print(f"{t[:34]:34} {k:>12} {exp:>7.1f} {fold:>9.2f} {pv:>10.3g}")
        out.append((t, topn, k, exp, fold, pv))

    if glen is not None:
        tl = [float(glen[j]) for j in tgt_idx if glen[j] and glen[j] > 0]
        cl = [float(glen[j]) for j in ctl_idx if glen[j] and glen[j] > 0]
        if tl and cl:
            mt, mc = float(np.median(tl)), float(np.median(cl))
            print(f"\n=== 基因长度审计 ===")
            print(f"  错位组中位长度={mt:,.0f}  对照组中位长度={mc:,.0f}  比值={mt/mc:.3f}")
            out.append(("__gene_length__", len(tl), len(cl), mt, mc, mt / mc))

    po = os.path.join(RES, f"celltype_enrichment_{organ}.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("cell_type\ttopN\tn_target_in_top\texpected\tfold\tp_value\n")
        for r in out:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6g}\t{r[4]:.6g}\t{r[5]:.6g}\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

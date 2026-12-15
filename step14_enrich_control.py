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
    for r in rd(os.path.join(RES, "coloc_out", f"{organ}_coloc_blood.tsv")):
        v = {k: (gv(r, k) or 0.0) for k in ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]}
        if v["PP.H3"] >= max(v.values()) and r["ensg"]:
            tgt.add(r["ensg"])
    return tgt

def main():
    h5, organ = sys.argv[1], sys.argv[2]
    tgt = h3_targets(organ)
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
    gi = {g: i for i, g in enumerate(genes)}
    ti = np.array([gi[g] for g in tgt if g in gi])
    mask = np.ones(len(genes), dtype=bool)
    mask[ti] = False
    bi = np.where(mask)[0]
    print(f"[{organ}] target={len(ti)}  background={len(bi):,}", flush=True)

    mean_mat = np.zeros((len(types), len(genes)), dtype=np.float32)
    for i, t in enumerate(types):
        mean_mat[i] = np.asarray(X[ct == t].mean(axis=0)).ravel()
    overall = np.asarray(X.mean(axis=0)).ravel()

    u, pv = mannwhitneyu(overall[ti], overall[bi], alternative="two-sided")
    print(f"\n[整体表达] 目标中位={np.median(overall[ti]):.3f}  背景中位={np.median(overall[bi]):.3f} "
          f"AUC={u/(len(ti)*len(bi)):.3f}  p={pv:.3g}")

    rows = []
    u, pv_all = mannwhitneyu(overall[ti], overall[bi], alternative="two-sided")
    rows.append(("__overall_expression__", len(ti), u / (len(ti) * len(bi)),
                 u / (len(ti) * len(bi)), pv_all))

    print(f"\n=== 扣除整体表达后的 MWU (相对得分) ===")
    print(f"{'cell_type':32} {'原始AUC':>8} {'配平AUC':>8} {'p':>11}")
    for i, t in enumerate(types):
        raw = np.log1p(mean_mat[i])
        u0, _ = mannwhitneyu(raw[ti], raw[bi], alternative="two-sided")
        rel = raw - np.log1p(overall)
        u1, p1 = mannwhitneyu(rel[ti], rel[bi], alternative="two-sided")
        a0, a1 = u0 / (len(ti) * len(bi)), u1 / (len(ti) * len(bi))
        rows.append((t, len(ti), a0, a1, p1))
        print(f"{t[:32]:32} {a0:>8.3f} {a1:>8.3f} {p1:>11.3g}")

    print(f"\n=== 整体表达十分位分层内的 AUC (最严格配平) ===")
    qs = np.percentile(overall[bi], np.arange(10, 100, 10))
    for k in range(10):
        lo = -1e9 if k == 0 else qs[k - 1]
        hi = 1e9 if k == 9 else qs[k]
        sel_b = bi[(overall[bi] > lo) & (overall[bi] <= hi)]
        sel_t = ti[(overall[ti] > lo) & (overall[ti] <= hi)]
        if len(sel_t) < 5 or len(sel_b) < 20:
            continue
        best = None
        for i, t in enumerate(types):
            rel = np.log1p(mean_mat[i]) - np.log1p(overall)
            u, p = mannwhitneyu(rel[sel_t], rel[sel_b], alternative="two-sided")
            auc = u / (len(sel_t) * len(sel_b))
            if best is None or abs(auc - 0.5) > abs(best[1] - 0.5):
                best = (t, auc, p)
        print(f"  D{k+1}: n_target={len(sel_t):>3} n_bg={len(sel_b):>5}  "
              f"最大偏离 {best[0][:26]:26} AUC={best[1]:.3f} p={best[2]:.3g}")

    po = os.path.join(RES, f"enrich_control_{organ}.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("cell_type\tn_target\tauc_raw\tauc_adjusted\tp_adjusted\n")
        for t, n, a0, a1, p1 in rows:
            fo.write(f"{t}\t{n}\t{a0:.6g}\t{a1:.6g}\t{p1:.6g}\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

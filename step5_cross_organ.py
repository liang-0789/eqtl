# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, itertools
import numpy as np
from scipy.stats import hypergeom

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
Z_STRONG = 10.0
Z_WEAK = 5.45

def load_organ(organ):
    p = os.path.join(RES, f"step3_{organ}_mr.tsv")
    if not os.path.exists(p):
        print(f"[skip] {organ}: {os.path.basename(p)} 不存在", flush=True)
        return None
    out = {}
    with open(p, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["sign_disc"]:
                continue
            ensg = fl[ix["ensg"]].strip()
            if not ensg:
                continue

            def fnum(c):
                try:
                    return float(fl[ix[c]])
                except Exception:
                    return float("nan")

            out[ensg] = dict(gene=fl[ix["gene"]], rsid=fl[ix["rsid"]].strip(),
                             z_blood=fnum("z_blood"), q=fnum("q_diff"),
                             disc=fl[ix["sign_disc"]].strip().lower() in ("true", "1", "yes"))
    n_sig = sum(1 for v in out.values() if v["disc"] and v["q"] == v["q"] and v["q"] < 0.05)
    print(f"[load] {organ:<10} genes={len(out):,}  disc={sum(v['disc'] for v in out.values()):,}"
          f"  disc&q<0.05={n_sig:,}", flush=True)
    return out

def flag(d, g, key):
    v = d[g]
    if not v["disc"]:
        return False
    if key == "A":
        return True
    return v["q"] == v["q"] and v["q"] < 0.05

def pair_stats(a, b, key, mask=None):
    
    common = [g for g in (set(a) & set(b)) if mask is None or g in mask]
    common.sort()
    N = len(common)
    if N == 0:
        return None
    d1 = sum(flag(a, g, key) for g in common)
    d2 = sum(flag(b, g, key) for g in common)
    both = [g for g in common if flag(a, g, key) and flag(b, g, key)]
    k = len(both)
    exp = (d1 * d2 / N) if N else float("nan")
    p = hypergeom.sf(k - 1, N, d1, d2) if (N and d1 and d2 and k) else 1.0
    share_all = float(np.mean([a[g]["rsid"] == b[g]["rsid"] for g in common]))
    share_both = float(np.mean([a[g]["rsid"] == b[g]["rsid"] for g in both])) if k else float("nan")
    weak_all = float(np.mean([abs(a[g]["z_blood"]) < Z_WEAK for g in common]))
    weak_both = float(np.mean([abs(a[g]["z_blood"]) < Z_WEAK for g in both])) if k else float("nan")
    return dict(N=N, d1=d1, d2=d2, obs=k, exp=exp,
                enrich=(k / exp if exp else float("nan")), p=p,
                share_all=share_all, share_both=share_both,
                weak_all=weak_all, weak_both=weak_both, genes=both)

def main():
    dat = {}
    for o in ORGANS:
        d = load_organ(o)
        if d is not None:
            dat[o] = d
    organs = [o for o in ORGANS if o in dat]
    if len(organs) < 2:
        print("可用器官不足 2 个, 退出")
        return
    print(f"\n可用器官: {', '.join(organs)}\n")

    rows = []
    print("=" * 100)
    print(f"{'pair':<26}{'thr':<10}{'N':>7}{'d1':>6}{'d2':>6}{'obs':>5}{'exp':>8}{'enrich':>8}"
          f"{'p_hyper':>11}{'rsid_sh':>8}{'wk_all':>7}{'wk_obs':>7}")
    for o1, o2 in itertools.combinations(organs, 2):
        pair = f"{o1} x {o2}"
        a, b = dat[o1], dat[o2]
        for key, thr in (("A", "sign"), ("B", "sign+q")):
            st = pair_stats(a, b, key)
            if st is None:
                continue
            rows.append(dict(pair=f"{o1}|{o2}", threshold=thr, strata="all", **st))
            print(f"{pair:<26}{thr:<10}{st['N']:>7,}{st['d1']:>6,}{st['d2']:>6,}{st['obs']:>5,}"
                  f"{st['exp']:>8.1f}{st['enrich']:>8.2f}{st['p']:>11.2e}"
                  f"{st['share_all']:>8.2f}{st['weak_all']*100:>6.1f}%{st['weak_both']*100:>6.1f}%")
        strong = {g for g in (set(a) & set(b)) if abs(a[g]["z_blood"]) >= Z_STRONG}
        for key, thr in (("A", "sign"), ("B", "sign+q")):
            st = pair_stats(a, b, key, mask=strong)
            if st is None:
                continue
            rows.append(dict(pair=f"{o1}|{o2}", threshold=thr, strata=f"z>={Z_STRONG:.0f}", **st))
            print(f"{pair:<26}{thr+'(|z|>10)':<10}{st['N']:>7,}{st['d1']:>6,}{st['d2']:>6,}{st['obs']:>5,}"
                  f"{st['exp']:>8.1f}{st['enrich']:>8.2f}{st['p']:>11.2e}"
                  f"{st['share_all']:>8.2f}{st['weak_all']*100:>6.1f}%{st['weak_both']*100:>6.1f}%")

    all_ensg = set()
    for o in organs:
        all_ensg |= set(dat[o])
    mat = []
    for g in all_ensg:
        n_pair = sum(1 for o in organs if g in dat[o])
        if n_pair < 2:
            continue
        rec = dict(ensg=g, gene="", n_pair=n_pair, n_disc=0, n_disc_sig=0)
        for o in organs:
            if g in dat[o]:
                v = dat[o][g]
                dg = v["disc"]
                sq = dg and v["q"] == v["q"] and v["q"] < 0.05
                rec[f"disc_{o}"] = int(dg)
                rec[f"q_{o}"] = v["q"]
                rec["n_disc"] += int(dg)
                rec["n_disc_sig"] += int(sq)
                if not rec["gene"]:
                    rec["gene"] = v["gene"]
            else:
                rec[f"disc_{o}"] = ""
                rec[f"q_{o}"] = ""
        mat.append(rec)
    mat.sort(key=lambda r: (-r["n_disc"], -r["n_disc_sig"]))

    print("\n" + "=" * 100)
    print("三/四器官共同错位 (sign; 括号内为 q<0.05 个数):")
    for nmin in (3, 4):
        sub = [r for r in mat if r["n_pair"] >= nmin and r["n_disc"] >= nmin]
        print(f"  >= {nmin} 器官错位: {len(sub)} 个基因", end="")
        if sub:
            sig = sum(1 for r in sub if r["n_disc_sig"] >= nmin)
            print(f"  (其中 >= {nmin} 器官 sign+q 同时成立: {sig})")
            for r in sub[:15]:
                print(f"      {r['gene']:<14}{r['ensg']:<18}n_pair={r['n_pair']} n_disc={r['n_disc']}"
                      f" n_sig={r['n_disc_sig']}")
        else:
            print()

    po1 = os.path.join(RES, "step5_cross_organ_v2.tsv")
    cols = ["pair", "threshold", "strata", "N", "d1", "d2", "obs", "exp", "enrich", "p",
            "share_all", "share_both", "weak_all", "weak_both"]
    with open(po1, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                              for c in cols) + "\n")
    print(f"\n[saved] {po1}")

    po2 = os.path.join(RES, "step5_discordance_matrix.tsv")
    mcols = ["ensg", "gene", "n_pair", "n_disc", "n_disc_sig"] + \
            [f"disc_{o}" for o in organs] + [f"q_{o}" for o in organs]
    with open(po2, "w", encoding="utf-8") as f:
        f.write("\t".join(mcols) + "\n")
        for r in mat:
            f.write("\t".join(f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                              for c in mcols) + "\n")
    print(f"[saved] {po2}  (genes={len(mat):,})")

if __name__ == "__main__":
    main()

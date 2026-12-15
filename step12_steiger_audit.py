# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, gzip, csv, math

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
EGFR = os.path.join(_paths.DKD, "coloc", "stanzick_egfr.txt.gz")
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
NSAMP = {"kidney": 103, "colon": 418, "esophagus": 614, "atrium": 459}

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def is_disc(r):
    return str(r["sign_disc"]).strip().lower() in ("true", "1", "yes")

def load_egfr_n(need_rsid):
    n = {}
    with gzip.open(EGFR, "rt", encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        i_rs, i_n = ix["RSID"], ix["n"]
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= i_n:
                continue
            r = fl[i_rs]
            if r in need_rsid:
                try:
                    n[r] = float(fl[i_n])
                except Exception:
                    pass
    return n

def main():
    all_rows = {}
    need = set()
    for o in ORGANS:
        rows = rd(os.path.join(RES, f"step3_{o}_mr.tsv"))
        all_rows[o] = rows
        need |= {r["rsid"] for r in rows}
    print(f"读取 eGFR 样本量 (需要 {len(need):,} 个 rsid)...", flush=True)
    egfr_n = load_egfr_n(need)
    print(f"  匹配到 {len(egfr_n):,}", flush=True)

    out = []
    print(f"\n=== 第3项 Steiger 方向检验 ===")
    print(f"{'organ':10} {'grp':12} {'n':>6} {'%Steiger通过':>13} {'med r2_expr':>12} {'med r2_out':>11}")
    for o in ORGANS:
        for grp, want in [("disc", True), ("concordant", False)]:
            sel = []
            for r in all_rows[o]:
                if is_disc(r) != want:
                    continue
                ne = egfr_n.get(r["rsid"])
                zb, ze, nb = gv(r, "z_blood"), gv(r, "z_egfr"), gv(r, "n_blood")
                if ne is None or zb is None or ze is None or nb is None or nb <= 0:
                    continue
                r2e = zb * zb / (zb * zb + nb)
                r2o = ze * ze / (ze * ze + ne)
                sel.append((r2e > r2o, r2e, r2o))
            if not sel:
                continue
            n = len(sel)
            p = sum(1 for x in sel if x[0]) / n
            me = sorted(x[1] for x in sel)[n // 2]
            mo = sorted(x[2] for x in sel)[n // 2]
            print(f"{o:10} {grp:12} {n:>6} {100*p:>12.2f}% {me:>12.3e} {mo:>11.3e}")
            out.append(("steiger", o, grp, n, p, me, mo))

    print(f"\n=== 第4项(a) 错位率 vs 共享变异数 nsnps ===")
    print(f"{'nsnps分箱':>16} {'n':>6} {'错位率':>8}")
    pooled = []
    for o in ORGANS:
        p = os.path.join(RES, "coloc_out", f"{o}_coloc_blood.tsv")
        if not os.path.exists(p):
            continue
        for r in rd(p):
            ns = gv(r, "nsnps")
            if ns is None:
                continue
            pooled.append((ns, str(r["sign_disc"]).strip().lower() == "true"))
    if pooled:
        ns = sorted(x[0] for x in pooled)
        cuts = [ns[int(len(ns) * q)] for q in (0.25, 0.5, 0.75)]
        bins = [(0, cuts[0]), (cuts[0], cuts[1]), (cuts[1], cuts[2]), (cuts[2], 10 ** 12)]
        for lo, hi in bins:
            g = [d for v, d in pooled if lo <= v < hi]
            if g:
                print(f"{f'{lo:.0f}-{hi:.0f}':>16} {len(g):>6} {100*sum(g)/len(g):>7.2f}%")
                out.append(("nsnps_bin", "ALL", f"{lo:.0f}-{hi:.0f}", len(g), sum(g) / len(g), 0, 0))

    print(f"\n=== 第4项(c) 器官功效梯度 ===")
    print(f"{'organ':10} {'样本量':>7} {'eGene数':>9} {'错位率':>8}")
    for o in ORGANS:
        lp = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
        if not os.path.exists(lp):
            continue
        ng = len(rd(lp))
        rows = all_rows[o]
        dr = sum(1 for r in rows if is_disc(r)) / len(rows)
        print(f"{o:10} {NSAMP[o]:>7} {ng:>9} {100*dr:>7.2f}%")
        out.append(("power", o, "gradient", NSAMP[o], dr, ng, 0))

    po = os.path.join(RES, "steiger_extra_audit.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("module\torgan\tgroup\tn\tvalue1\tvalue2\tvalue3\n")
        for r in out:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.6g}\t{r[5]:.6g}\t{r[6]:.6g}\n")
    print(f"\n[saved] {po}")

if __name__ == "__main__":
    main()

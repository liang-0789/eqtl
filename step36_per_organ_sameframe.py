# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import glob
import math
from math import comb

import numpy as np

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
OUT = os.path.join(REF, "susie_all", "out")

ORGANS = ["kidney", "colon", "esophagus", "atrium"]
OO_PAIRS = {o: [p for p in [
    "kidney_vs_colon", "kidney_vs_esophagus", "kidney_vs_atrium",
    "colon_vs_esophagus", "colon_vs_atrium", "atrium_vs_esophagus"] if o in p]
    for o in ORGANS}
BT_PAIR = {"kidney": "blood_vs_kidney", "colon": "blood_vs_colon",
           "esophagus": "blood_vs_esophagus", "atrium": "blood_vs_atrium"}
NBOOT = 2000
RNG = np.random.default_rng(20261022)

def fisher2(a, b, c, d):
    n = a + b + c + d
    r1, c1 = a + b, a + c
    if n == 0 or r1 in (0, n) or c1 in (0, n):
        return float("nan")

    def p(x):
        return comb(r1, x) * comb(n - r1, c1 - x) / comb(n, c1)
    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    p0 = p(a)
    return min(1.0, sum(p(x) for x in range(lo, hi + 1) if p(x) <= p0 * (1 + 1e-9)))

def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 3
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)

def load():
    require(OUT, "susie_all/out 目录")
    rows = []
    for p in sorted(glob.glob(os.path.join(OUT, "shard_*.tsv"))):
        with open(p, encoding="utf-8") as f:
            rd = csv.DictReader(f, delimiter="\t")
            for r in rd:
                rows.append((r["layer"], r["pair"], r["gene"],
                             r["pp_orig_fullwin"], r["susie_main"],
                             (r.get("note") or "").strip()))
    return rows

def metrics(sub):
    
    n = len(sub)
    a_all = sum(1 for x in sub if x[3] == "H3")
    cls = [x for x in sub if x[5] == "" and x[4] in ("H3", "H4")]
    nc = len(cls)
    a3 = sum(1 for x in cls if x[3] == "H3")
    a4 = sum(1 for x in cls if x[3] == "H4")
    s3 = sum(1 for x in cls if x[4] == "H3")
    s4 = sum(1 for x in cls if x[4] == "H4")
    return dict(n=n, n_cls=nc, a_all=a_all,
                abf_all=a_all / n if n else float("nan"),
                abf_cls=a3 / (a3 + a4) if a3 + a4 else float("nan"),
                susie_cls=s3 / (s3 + s4) if s3 + s4 else float("nan"),
                a3=a3, a4=a4, s3=s3, s4=s4)

def main():
    rows = load()
    print("[load] 座位=%d" % len(rows))
    by_lp = {}
    for r in rows:
        by_lp.setdefault((r[0], r[1]), []).append(r)

    print("\n【0】同框复现校验")
    chk = {}
    for lay in ("organ-organ", "blood-tissue(rand)"):
        v = [r for r in rows if r[0] == lay]
        m = metrics(v)
        chk[lay] = m
        print("  %-22s n=%5d  abf_H3_all=%.4f  abf_H3_class=%.4f  susie_H3_class=%.4f"
              % (lay, m["n"], m["abf_all"], m["abf_cls"], m["susie_cls"]))
    gap_abf = 100 * (chk["blood-tissue(rand)"]["abf_all"] - chk["organ-organ"]["abf_all"])
    gap_sus = 100 * (chk["blood-tissue(rand)"]["susie_cls"] - chk["organ-organ"]["susie_cls"])
    print("  => abf 全配对差 %+.1fpp（正文 +17.7）; susie 可判定差 %+.1fpp（正文 +18.6）"
          % (gap_abf, gap_sus))

    print("\n【1】逐组织对分解（同框）")
    print("  %-28s%6s%8s%10s%12s%14s" % ("pair", "n", "可判定", "abfH3全", "abfH3判定", "susieH3判定"))
    recs = []
    for lay in ("organ-organ", "blood-tissue(rand)"):
        for pair in sorted(p for (l, p) in by_lp if l == lay):
            m = metrics(by_lp[(lay, pair)])
            recs.append((lay, pair, m))
            print("  %-28s%6d%8d%10.1f%%%12.1f%%%14.1f%%" % (
                pair, m["n"], m["n_cls"], 100 * m["abf_all"],
                100 * m["abf_cls"], 100 * m["susie_cls"]))

    print("\n【2】逐器官层差（abf_H3_all，与正文同口径）")
    print("  %-12s%9s%12s%9s%12s%10s%9s%11s" % (
        "organ", "血-器官", "H3", "实体-实体", "H3", "差pp", "FisherP", "OR"))
    organ_tab = []
    for o in ORGANS:
        bt = metrics(by_lp[("blood-tissue(rand)", BT_PAIR[o])])
        oo_sub = [x for p in OO_PAIRS[o] for x in by_lp[("organ-organ", p)]]
        oo = metrics(oo_sub)
        d = 100 * (bt["abf_all"] - oo["abf_all"])
        a1, b1 = bt["a_all"], bt["n"] - bt["a_all"]
        a2, b2 = oo["a_all"], oo["n"] - oo["a_all"]
        pv = fisher2(a1, b1, a2, b2)
        orr = (a1 * b2) / (b1 * a2) if b1 and a2 else float("nan")
        organ_tab.append((o, bt, oo, d))
        print("  %-12s%9.1f%%%12d%9.1f%%%12d%+10.1f%9.2e%9.2f" % (
            o, 100 * bt["abf_all"], bt["a_all"], 100 * oo["abf_all"], oo["a_all"], d, pv, orr))

    print("\n【3】逐器官层差（susie_H3_class，可判定子集）")
    print("  %-12s%9s%12s%9s%12s%10s%9s%11s" % (
        "organ", "血-器官", "H3", "实体-实体", "H3", "差pp", "FisherP", "OR"))
    for o in ORGANS:
        bt = metrics(by_lp[("blood-tissue(rand)", BT_PAIR[o])])
        oo = metrics([x for p in OO_PAIRS[o] for x in by_lp[("organ-organ", p)]])
        d = 100 * (bt["susie_cls"] - oo["susie_cls"])
        a1, b1 = bt["s3"], bt["s4"]
        a2, b2 = oo["s3"], oo["s4"]
        pv = fisher2(a1, b1, a2, b2)
        orr = (a1 * b2) / (b1 * a2) if b1 and a2 else float("nan")
        print("  %-12s%9.1f%%%12d%9.1f%%%12d%+10.1f%9.2e%9.2f" % (
            o, 100 * bt["susie_cls"], bt["s3"], 100 * oo["susie_cls"], oo["s3"], d, pv, orr))

    print("\n【4】基因聚类自助（%d 次重抽，以基因为重抽单位）" % NBOOT)
    genes = sorted({r[2] for r in rows if r[0] in ("organ-organ", "blood-tissue(rand)")})
    gidx = {g: i for i, g in enumerate(genes)}

    def build(lay):
        cells = {}
        for r in rows:
            if r[0] != lay:
                continue
            arr = cells.setdefault(r[1], np.zeros((len(genes), 2), dtype=np.int32))
            k = gidx[r[2]]
            arr[k, 1] += 1
            if r[3] == "H3":
                arr[k, 0] += 1
        return cells

    c_oo = build("organ-organ")
    c_bt = build("blood-tissue(rand)")

    def org_gaps(gsel):
        out = {}
        for o in ORGANS:
            b = c_bt[BT_PAIR[o]][gsel].sum(0)
            oo = np.zeros(2, dtype=np.float64)
            for p in OO_PAIRS[o]:
                oo += c_oo[p][gsel].sum(0)
            pb = b[0] / b[1] if b[1] else np.nan
            po = oo[0] / oo[1] if oo[1] else np.nan
            out[o] = 100 * (pb - po)
        return out

    nb = len(genes)
    draws = {o: [] for o in ORGANS}
    contrast = []
    for _ in range(NBOOT):
        gsel = RNG.integers(0, nb, nb)
        g = org_gaps(gsel)
        for o in ORGANS:
            draws[o].append(g[o])
        other = np.mean([g[o] for o in ORGANS if o != "kidney"])
        contrast.append(g["kidney"] - other)
    print("  %-12s%14s%22s" % ("organ", "点估计pp", "95%CI(自助)"))
    for o, bt, oo, d in organ_tab:
        lo, hi = np.percentile(draws[o], [2.5, 97.5])
        print("  %-12s%+14.1f%22s" % (o, d, "[%+.1f, %+.1f]" % (lo, hi)))
    c0 = organ_tab[0][3] - np.mean([t[3] for t in organ_tab[1:]])
    c_lo, c_hi = np.percentile(contrast, [2.5, 97.5])
    p_sign = 2 * min(np.mean(np.array(contrast) >= 0), np.mean(np.array(contrast) <= 0))
    print("  肾 减去 其余三器官均值：%+.1f pp，95%%CI [%+.1f, %+.1f]，自助双侧 P=%.3f"
          % (c0, c_lo, c_hi, min(1.0, p_sign)))

    print("\n【5】层差跨器官异质性：pp 尺度差值中的差值（locus 级 Wald）")

    def gap_var(bt_m, oo_m, key="abf_all", nkey="n"):
        return (bt_m[key] * (1 - bt_m[key]) / bt_m[nkey]
                + oo_m[key] * (1 - oo_m[key]) / oo_m[nkey])

    print("  [全座位口径 abf_H3_all]")
    for o in ORGANS:
        bt = metrics(by_lp[("blood-tissue(rand)", BT_PAIR[o])])
        oo = metrics([x for p in OO_PAIRS[o] for x in by_lp[("organ-organ", p)]])
        go = 100 * (bt["abf_all"] - oo["abf_all"])
        vo = gap_var(bt, oo)
        rest = [t for t in organ_tab if t[0] != o]
        gr = np.mean([t[3] for t in rest])
        vr = sum(gap_var(t[1], t[2]) for t in rest) / (len(rest) ** 2)
        se = 100 * np.sqrt(vo + vr)
        z = (go - gr) / se
        pz = math.erfc(abs(z) / math.sqrt(2))
        print("  %-11s %+5.1f pp  vs 其余均值 %+5.1f pp  差=%+5.1f pp  SE=%.2f  z=%+.2f  P=%.3g"
              % (o, go, gr, go - gr, se, z, pz))

    print("  [可判定子集口径 abf_H3_class，图 5b 柱口径]")
    cls_tab = []
    for o in ORGANS:
        bt = metrics(by_lp[("blood-tissue(rand)", BT_PAIR[o])])
        oo = metrics([x for p in OO_PAIRS[o] for x in by_lp[("organ-organ", p)]])
        g = 100 * (bt["abf_cls"] - oo["abf_cls"])
        cls_tab.append((o, g))
        print("  %-11s 血-器官 %5.1f%%  实体-实体 %5.1f%%  差=%+5.1f pp"
              % (o, 100 * bt["abf_cls"], 100 * oo["abf_cls"], g))
    for o, g in cls_tab:
        rest = [t[1] for t in cls_tab if t[0] != o]
        gr = np.mean(rest)
        bt = metrics(by_lp[("blood-tissue(rand)", BT_PAIR[o])])
        oo = metrics([x for p in OO_PAIRS[o] for x in by_lp[("organ-organ", p)]])
        vo = gap_var(bt, oo, "abf_cls", "n_cls")
        vr = 0.0
        for t in cls_tab:
            if t[0] == o:
                continue
            b2 = metrics(by_lp[("blood-tissue(rand)", BT_PAIR[t[0]])])
            o2 = metrics([x for p in OO_PAIRS[t[0]] for x in by_lp[("organ-organ", p)]])
            vr += gap_var(b2, o2, "abf_cls", "n_cls") / (len(rest) ** 2)
        se = 100 * np.sqrt(vo + vr)
        z = (g - gr) / se
        print("  DiD %-7s %+5.1f vs %+5.1f  差=%+5.1f pp  z=%+.2f  P=%.3g"
              % (o, g, gr, g - gr, z, math.erfc(abs(z) / math.sqrt(2))))

    po = os.path.join(RES, "per_organ_sameframe.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("level\tunit\tn_total\tn_classifiable\tabf_H3_all\tabf_H3_class"
                "\tsusie_H3_class\too_n\too_n_classifiable\too_abf_H3_all"
                "\too_abf_H3_class\too_susie_H3_class\tgap_all_pp\tgap_class_pp"
                "\tci_lo\tci_hi\n")
        for lay, pair, m in recs:
            f.write("pair\t%s\t%d\t%d\t%.6g\t%.6g\t%.6g\t\t\t\t\t\t\t\t\t\n" % (
                pair, m["n"], m["n_cls"], m["abf_all"], m["abf_cls"], m["susie_cls"]))
        for o, bt, oo, d in organ_tab:
            lo, hi = np.percentile(draws[o], [2.5, 97.5])
            dcl = 100 * (bt["abf_cls"] - oo["abf_cls"])
            f.write("organ\t%s\t%d\t%d\t%.6g\t%.6g\t%.6g\t%d\t%d\t%.6g\t%.6g\t%.6g"
                    "\t%.4f\t%.4f\t%.4f\t%.4f\n" % (
                        o, bt["n"], bt["n_cls"], bt["abf_all"], bt["abf_cls"],
                        bt["susie_cls"], oo["n"], oo["n_cls"], oo["abf_all"],
                        oo["abf_cls"], oo["susie_cls"], d, dcl, lo, hi))
    print("\n[saved] " + po)

if __name__ == "__main__":
    main()

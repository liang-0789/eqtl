# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import glob
from math import comb

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
OUT = os.path.join(REF, "susie_all", "out")
LAYERS = ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]
BINS = ["<0.1", "0.1-0.5", ">=0.5"]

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

def cls(v):
    return [r for r in v if r["note"].strip() == "" and r["susie_main"] in ("H3", "H4")]

def rates(s):
    return (sum(1 for r in s if r["pp_orig_fullwin"] == "H3"),
            sum(1 for r in s if r["pp_orig_fullwin"] == "H4"),
            sum(1 for r in s if r["susie_main"] == "H3"),
            sum(1 for r in s if r["susie_main"] == "H4"))

def main():
    require(OUT, "susie_all/out 目录")
    rows = []
    for p in sorted(glob.glob(os.path.join(OUT, "shard_*.tsv"))):
        with open(p, encoding="utf-8") as f:
            rows += list(csv.DictReader(f, delimiter="\t"))
    print("[load] 座位=%d" % len(rows))
    res = []
    print("")
    print("【1】同基数三层对比（全部异 lead 对）")
    print("%-24s%7s%8s%10s%12s%14s%16s" % ("层", "总数", "可判定", "不可判定",
          "abfH3%(全)", "abfH3%(判定)", "susieH3%(判定)"))
    agg = {}
    for lay in LAYERS:
        v = [r for r in rows if r["layer"] == lay]
        c = cls(v)
        a3, a4, s3, s4 = rates(c)
        aA = sum(1 for r in v if r["pp_orig_fullwin"] == "H3")
        agg[lay] = dict(n=len(v), cl=len(c), aA=aA, a3=a3, a4=a4, s3=s3, s4=s4)
        pa = a3 / (a3 + a4) if a3 + a4 else float("nan")
        ps = s3 / (s3 + s4) if s3 + s4 else float("nan")
        print("%-24s%7d%8d%9.1f%%%11.1f%%%13.1f%%%15.1f%%" % (
            lay, len(v), len(c), 100 * (len(v) - len(c)) / len(v),
            100 * aA / len(v), 100 * pa, 100 * ps))
        res.append(("ALL", lay, len(v), len(c), aA / len(v), pa, ps))

    print("")
    print("【2】按 LD 分箱")
    for lay in LAYERS:
        for b in BINS:
            v = [r for r in rows if r["layer"] == lay and r["ld_bin"] == b]
            c = cls(v)
            if not c:
                continue
            a3, a4, s3, s4 = rates(c)
            pa = a3 / (a3 + a4) if a3 + a4 else float("nan")
            ps = s3 / (s3 + s4) if s3 + s4 else float("nan")
            print("  %-22s%-10s n=%5d 判定=%5d  abf-H3 %5.1f%%  susie-H3 %5.1f%%  翻转%+5.1fpp" % (
                lay, b, len(v), len(c), 100 * pa, 100 * ps, 100 * (ps - pa)))
            res.append((b, lay, len(v), len(c), pa, pa, ps))

    print("")
    print("【3】关键对比：实体-实体 vs 血液-实体（随机公平对照）")
    oo, br = agg["organ-organ"], agg["blood-tissue(rand)"]
    combos = [
        ("abf 全部配对", (oo["aA"], oo["n"] - oo["aA"]), (br["aA"], br["n"] - br["aA"])),
        ("abf 可判定子集", (oo["a3"], oo["a4"]), (br["a3"], br["a4"])),
        ("susie 可判定子集", (oo["s3"], oo["s4"]), (br["s3"], br["s4"])),
    ]
    for tag, x, y in combos:
        a1, a2 = x
        b1, b2 = y
        if a1 + a2 == 0 or b1 + b2 == 0:
            continue
        p = fisher2(a1, a2, b1, b2)
        print("  %-18s 实体-实体 %4d/%-5d=%5.1f%%  血液-实体 %4d/%-5d=%5.1f%%  差=%+5.1fpp  Fisher p=%.4g" % (
            tag, a1, a1 + a2, 100 * a1 / (a1 + a2), b1, b1 + b2, 100 * b1 / (b1 + b2),
            100 * (b1 / (b1 + b2) - a1 / (a1 + a2)), p))
    be = agg["blood-tissue(enriched)"]
    print("  [富集集·仅敏感性] abf %.1f%%  abf判定 %.1f%%  susie判定 %.1f%%" % (
        100 * be["aA"] / be["n"], 100 * be["a3"] / (be["a3"] + be["a4"]),
        100 * be["s3"] / (be["s3"] + be["s4"])))

    po = os.path.join(RES, "fullset_layer_contrast.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("subset\tlayer\tn_total\tn_classifiable\tabf_H3_all\tabf_H3_class\tsusie_H3_class\n")
        for r in res:
            f.write("%s\t%s\t%d\t%d\t%.6g\t%.6g\t%.6g\n" % r)
    print("")
    print("[saved] " + po)

if __name__ == "__main__":
    main()

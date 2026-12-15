# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
from collections import defaultdict, Counter

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
WA = os.path.join(REF, "susie_all")
WIN = 100_000

def main():
    require(os.path.join(WA, "loci.tsv"), "susie_all/loci.tsv 中间产物")
    loci = list(csv.DictReader(open(os.path.join(WA, "loci.tsv"), encoding="utf-8"),
                               delimiter="\t"))
    print(f"[load] loci={len(loci):,}")
    lead = {}
    with open(os.path.join(RES, "lead_ld_pairs.tsv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            lead[(r["layer"], r["pair"], r["gene"])] = (r["pos19_a"], r["pos19_b"], r["r2"])

    rows = []
    miss = 0
    for m in loci:
        f = os.path.join(WA, "ss", m["locus_id"] + ".tsv")
        if not os.path.exists(f):
            miss += 1
            continue
        lp = lead.get((m["layer"], m["pair"], m["gene"]))
        if lp is None:
            miss += 1
            continue
        pa, pb = int(lp[0]), int(lp[1])
        lo = min(pa, pb) - WIN
        hi = max(pa, pb) + WIN
        zt, zb = [], []
        with open(f, encoding="utf-8") as fh:
            fh.readline()
            for line in fh:
                p = line.split("\t")
                if len(p) < 14:
                    continue
                try:
                    pos = int(p[3])
                    if pos < lo or pos > hi:
                        continue
                    bt, st = float(p[7]), float(p[8])
                    bb, sb = float(p[11]), float(p[12])
                except Exception:
                    continue
                if st > 0:
                    zt.append(abs(bt / st))
                if sb > 0:
                    zb.append(abs(bb / sb))
        if len(zt) < 5 or len(zb) < 5:
            miss += 1
            continue
        zt.sort(reverse=True)
        zb.sort(reverse=True)
        rows.append((m["layer"], m["ld_bin"], m["coloc_pp"],
                     zt[0], zt[1] / zt[0] if zt[0] else float("nan"),
                     zb[0], zb[1] / zb[0] if zb[0] else float("nan")))
    print(f"[scan] 可用座位={len(rows):,}  跳过={miss}")

    def summar(v):
        v = sorted(v)
        n = len(v)
        return (n, v[n // 2], v[int(n * 0.10)], v[int(n * 0.90)])

    print("\n===== top2/top1 |z| 比值（越接近 1 = lead 归属越不稳）=====")
    print(f"{'层':<24}{'分箱':<10}{'n':>6}{'中位':>8}{'q10':>8}{'q90':>8}"
          f"{'>=0.9 占':>11}{'>=0.99 占':>11}")
    out = []
    combos = [("organ-organ", "<0.1"), ("organ-organ", "0.1-0.5"), ("organ-organ", ">=0.5"),
              ("blood-tissue(rand)", "<0.1"), ("blood-tissue(rand)", "0.1-0.5"),
              ("blood-tissue(rand)", ">=0.5"),
              ("blood-tissue(enriched)", "<0.1"), ("blood-tissue(enriched)", ">=0.5")]
    for lay, b in combos:
        rat = sorted(min(r[4], r[6]) for r in rows if r[0] == lay and r[1] == b)
        n = len(rat)
        if n < 20:
            continue
        p90 = sum(1 for x in rat if x >= 0.9) / n
        p99 = sum(1 for x in rat if x >= 0.99) / n
        print(f"{lay:<24}{b:<10}{n:>6}{rat[n//2]:>8.3f}{rat[n//10]:>8.3f}"
              f"{rat[9*n//10]:>8.3f}{100*p90:>10.1f}%{100*p99:>10.1f}%")
        out.append((lay, b, n, rat[n//2], p90, p99))

    print("\n===== 参考：lead 的 |z| 量级（窗口内 top1）=====")
    for lay in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
        z = sorted(min(r[3], r[5]) for r in rows if r[0] == lay)
        if z:
            print(f"  {lay:<24} n={len(z):>5}  较弱臂 top1 |z| 中位={z[len(z)//2]:.2f}  "
                  f"q10={z[len(z)//10]:.2f}")

    print("\n===== 判读 =====")
    allr = sorted(min(r[4], r[6]) for r in rows)
    n = len(allr)
    p90 = sum(1 for x in allr if x >= 0.9) / n
    p99 = sum(1 for x in allr if x >= 0.99) / n
    print(f"  全体: n={n:,}  top2/top1 中位={allr[n//2]:.3f}  "
          f">=0.90 占 {100*p90:.1f}%  >=0.99 占 {100*p99:.1f}%")
    print("  若 >=0.99 占比很低 -> lead 归属稳定, '同/异 lead' 划分可信")
    print("  若 >=0.99 占比高 -> 相当比例的 lead 是随机二选一, 划分不可靠")

    po = os.path.join(RES, "lead_stability.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("layer\tld_bin\tn\tmedian_ratio\tpct_ge_0.90\tpct_ge_0.99\n")
        for r in out:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6g}\t{r[4]:.6g}\t{r[5]:.6g}\n")
        f.write(f"ALL\tall\t{n}\t{allr[n//2]:.6g}\t{p90:.6g}\t{p99:.6g}\n")
    print(f"\n[saved] {po}")

if __name__ == "__main__":
    main()

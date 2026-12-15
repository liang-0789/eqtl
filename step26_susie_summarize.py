# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import math
from collections import defaultdict, Counter

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
SRC = os.environ.get("FIBROQTL_SUSIE_OUT", os.path.join(REF, "susie", "out"))
TAG = os.environ.get("FIBROQTL_SUMMARY_TAG", "")
LAYERS = ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]

def load_rows():
    
    import glob
    fs = sorted(glob.glob(os.path.join(SRC, "shard_*.tsv")))
    if not fs:
        fs = [os.path.join(SRC, "susie_results.tsv")]
    rows = []
    for p in fs:
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8") as f:
            rows += list(csv.DictReader(f, delimiter="\t"))
    print(f"[load] 分片={len(fs)}  记录={len(rows):,}")
    return rows

def wilson(k, n):
    if n == 0:
        return float("nan"), float("nan")
    z = 1.959964
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)

def main():
    rows = load_rows()

    grp = lambda r: "target(H3@r2<0.1)" if r["pp_orig_fullwin"] == "H3" else "control(H4@r2>=0.5)"

    po = os.path.join(RES, f"susie_coloc_summary{TAG}.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("group\tlayer\tn\tsusie_H3\tsusie_H4\tsusie_ambig\tno_cs_pair\t"
                 "error\tpct_susie_H4\tci_lo\tci_hi\t"
                 "abfwin_H3\tabfwin_H4\tpct_abfwin_H4\n")
        print(f"\n{'组':<24}{'层':<24}{'n':>6}{'susieH3':>9}{'susieH4':>9}"
              f"{'ambig':>7}{'noCS':>6}{'err':>5}{'%H4':>8}")
        for g in ["target(H3@r2<0.1)", "control(H4@r2>=0.5)"]:
            for lay in LAYERS + ["ALL"]:
                sub = [r for r in rows if grp(r) == g and (lay == "ALL" or r["layer"] == lay)]
                if not sub:
                    continue
                c = Counter(r["susie_main"] for r in sub)
                ncs = sum(1 for r in sub if r["note"] == "no_cs_pair")
                err = sum(1 for r in sub if r["note"].startswith(("err", "runsusie_fail")) or
                          r["note"] in ("missing_input", "too_few_snp"))
                n = len(sub)
                kH3 = c.get("H3", 0)
                kH4 = c.get("H4", 0)
                nv = kH3 + kH4
                pH4 = kH4 / nv if nv else float("nan")
                lo, hi = wilson(kH4, nv)
                aH4 = sum(1 for r in sub if r.get("abf_win_main") == "H4")
                aH3 = sum(1 for r in sub if r.get("abf_win_main") == "H3")
                pA = aH4 / (aH3 + aH4) if (aH3 + aH4) else float("nan")
                print(f"{g:<24}{lay:<24}{n:>6}{kH3:>9}{kH4:>9}"
                      f"{c.get('ambig',0):>7}{ncs:>6}{err:>5}"
                      f"{100*pH4:>7.1f}%")
                fo.write(f"{g}\t{lay}\t{n}\t{kH3}\t{kH4}\t{c.get('ambig',0)}\t{ncs}\t{err}\t"
                         f"{pH4:.6g}\t{lo:.6g}\t{hi:.6g}\t{aH3}\t{aH4}\t{pA:.6g}\n")
    print(f"[saved] {po}")

    pt = os.path.join(RES, f"susie_coloc_transitions{TAG}.tsv")
    with open(pt, "w", encoding="utf-8") as fo:
        fo.write("group\tstep\tn\tfrom\tto\tn_move\tpct_move\n")
        for g in ["target(H3@r2<0.1)", "control(H4@r2>=0.5)"]:
            sub = [r for r in rows if grp(r) == g]
            frm = "H3" if g.startswith("target") else "H4"
            n1 = sum(1 for r in sub if r.get("abf_win_main") != frm)
            fo.write(f"{g}\tfullwin_abf->win_abf\t{len(sub)}\t{frm}\tother\t{n1}\t"
                     f"{n1/max(len(sub),1):.6g}\n")
            sub2 = [r for r in sub if r.get("abf_win_main") == frm]
            n2 = sum(1 for r in sub2 if r.get("susie_main") not in (frm, "ambig"))
            fo.write(f"{g}\twin_abf->susie\t{len(sub2)}\t{frm}\tother\t{n2}\t"
                     f"{n2/max(len(sub2),1):.6g}\n")
            n3 = sum(1 for r in sub if r.get("susie_main") not in (frm, "ambig"))
            fo.write(f"{g}\tfullwin_abf->susie\t{len(sub)}\t{frm}\tother\t{n3}\t"
                     f"{n3/max(len(sub),1):.6g}\n")
            print(f"\n[{g}] 全窗口abf->窗口abf 翻转 {n1}/{len(sub)} "
                  f"({100*n1/max(len(sub),1):.1f}%) | "
                  f"窗口abf({frm},n={len(sub2)})->susie 翻转 {n2} "
                  f"({100*n2/max(len(sub2),1):.1f}%) | "
                  f"全窗口abf->susie 翻转 {n3} ({100*n3/max(len(sub),1):.1f}%)")
    print(f"[saved] {pt}")

if __name__ == "__main__":
    main()

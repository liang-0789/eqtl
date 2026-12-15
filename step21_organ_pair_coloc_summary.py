# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import itertools
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
PAIRS = ["kidney_vs_colon", "kidney_vs_esophagus", "kidney_vs_atrium",
         "colon_vs_esophagus", "colon_vs_atrium", "atrium_vs_esophagus"]
PAIRS_BLOOD = ["blood_vs_kidney", "blood_vs_colon",
               "blood_vs_esophagus", "blood_vs_atrium"]
MIN_SNPS = 200
PP = ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return None

def main_pp(r):
    v = {k: (gv(r, k) or 0.0) for k in PP}
    m = max(v.values())
    for k in ["PP.H4", "PP.H3", "PP.H2", "PP.H1", "PP.H0"]:
        if v[k] == m:
            return k.replace("PP.", "")
    return "?"

def summarise(groups):
    
    out = {}
    for grp, g in groups.items():
        if not g:
            continue
        n = len(g)
        h3 = sum(1 for m, _, _ in g if m == "H3") / n
        h4 = sum(1 for m, _, _ in g if m == "H4") / n
        a3 = sorted(x[1] for x in g if x[1] is not None)
        a4 = sorted(x[2] for x in g if x[2] is not None)
        out[grp] = (n, h3, h4,
                    a3[len(a3) // 2] if a3 else float("nan"),
                    a4[len(a4) // 2] if a4 else float("nan"))
    return out

def main():
    rows_out = []
    print(f"{'layer':20} {'pair':22} {'grp':8} {'n':>5} {'%H3':>7} {'%H4':>7} "
          f"{'medH3':>7} {'medH4':>7}")

    def process(tags, layer):
        for tag in tags:
            cp = os.path.join(RES, "coloc_out", f"{tag}_coloc.tsv")
            sp = os.path.join(RES, "organ_pairs", f"{tag}_stratum.tsv")
            if not (os.path.exists(cp) and os.path.exists(sp)):
                print(f"  [skip] {tag} (missing input)")
                continue
            same = {r["gene"]: r["same_lead"].strip().lower() == "true" for r in rd(sp)}
            groups = defaultdict(list)
            for r in rd(cp):
                if r.get("note") != "ok":
                    continue
                ns = gv(r, "nsnps")
                if ns is None or ns < MIN_SNPS:
                    continue
                g = r["gene"]
                if g not in same:
                    continue
                grp = "同lead" if same[g] else "异lead"
                groups[grp].append((main_pp(r), gv(r, "PP.H3"), gv(r, "PP.H4")))
            groups["全部"] = groups["同lead"] + groups["异lead"]
            s = summarise(groups)
            for grp in ["全部", "同lead", "异lead"]:
                if grp not in s:
                    continue
                n, h3, h4, m3, m4 = s[grp]
                rows_out.append((layer, tag, grp, n, h3, h4, m3, m4))
                print(f"{layer:20} {tag:22} {grp:8} {n:>5} {100*h3:>6.1f}% "
                      f"{100*h4:>6.1f}% {m3:>7.3f} {m4:>7.3f}")

    process(PAIRS, "organ-organ")
    process(PAIRS_BLOOD, "blood-tissue(rand)")

    tf = os.path.join(RES, "tissue_specific_fraction.tsv")
    if os.path.exists(tf):
        for r in rd(tf):
            if r["organ"] != "ALL":
                continue
            n = int(float(r["n"]))
            rows_out.append(("blood-tissue(enriched)", "ALL_organs", r["grp"], n,
                             gv(r, "pct_H3"), gv(r, "pct_H4"),
                             gv(r, "median_PP_H3"), gv(r, "median_PP_H4")))
            print(f"{'blood-tissue(enr)':20} {'ALL_organs':22} {r['grp']:8} {n:>5} "
                  f"{100*gv(r,'pct_H3'):>6.1f}% {100*gv(r,'pct_H4'):>6.1f}% "
                  f"{gv(r,'median_PP_H3'):>7.3f} {gv(r,'median_PP_H4'):>7.3f}")

    po = os.path.join(RES, "organ_pair_coloc_summary.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("layer\tpair\tgrp\tn\tpct_H3\tpct_H4\tmedian_PP_H3\tmedian_PP_H4\n")
        for layer, pair, grp, n, h3, h4, m3, m4 in rows_out:
            fo.write(f"{layer}\t{pair}\t{grp}\t{n}\t{h3:.6g}\t{h4:.6g}\t{m3:.6g}\t{m4:.6g}\n")
    print(f"[saved] {po}")

    oo = [r[4] for r in rows_out if r[0] == "organ-organ" and r[2] == "异lead"]
    bt = [r[4] for r in rows_out if r[0] == "blood-tissue(rand)" and r[2] == "异lead"]
    if oo and bt:
        allv = oo + bt
        n1, n2 = len(oo), len(bt)
        m_oo, m_bt = sum(oo) / n1, sum(bt) / n2
        obs = m_bt - m_oo
        hit = tot = 0
        for combo in itertools.combinations(range(len(allv)), n2):
            s = set(combo)
            mb = sum(allv[i] for i in s) / n2
            mo = sum(allv[i] for i in range(len(allv)) if i not in s) / n1
            tot += 1
            if mb - mo >= obs:
                hit += 1
        p = hit / tot
        print(f"[test] 异lead H3: organ-organ={100*m_oo:.1f}% (n={n1} 对) vs "
              f"blood-tissue={100*m_bt:.1f}% (n={n2} 对); "
              f"配对级精确单侧 p(blood>organ)={p:.4f}")
        tp = os.path.join(RES, "organ_pair_coloc_test.tsv")
        with open(tp, "w", encoding="utf-8") as fo:
            fo.write("metric\torgan_organ\tblood_tissue\tn_pairs_oo\tn_pairs_bt\tp_one_sided\n")
            fo.write(f"diff_lead_pct_H3\t{m_oo:.6g}\t{m_bt:.6g}\t{n1}\t{n2}\t{p:.6g}\n")
        print(f"[saved] {tp}")

if __name__ == "__main__":
    main()

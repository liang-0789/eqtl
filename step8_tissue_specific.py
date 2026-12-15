# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
MIN_SNPS = 200

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def main_pp(r):
    v = {k: (gv(r, k) or 0.0) for k in ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]}
    m = max(v.values())
    for k in ["PP.H4", "PP.H3", "PP.H2", "PP.H1", "PP.H0"]:
        if v[k] == m:
            return k.replace("PP.", "")
    return "?"

blood_lead = {r["gene_id"]: r["rsid"] for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv"))}
tis_lead = {}
for o in ORGANS:
    p = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
    if os.path.exists(p):
        tis_lead[o] = {r["gene_id"]: r["rsid"] for r in rd(p)}

rows = rd(os.path.join(RES, "coloc_out", "all_organs_coloc_blood.tsv"))
stats = defaultdict(lambda: defaultdict(list))
out = []
for r in rows:
    if r.get("note") != "ok":
        continue
    ns = gv(r, "nsnps")
    if ns is None or ns < MIN_SNPS:
        continue
    o, ensg = r["organ"], r["ensg"]
    bl, tl = blood_lead.get(ensg), tis_lead.get(o, {}).get(ensg)
    if bl is None or tl is None:
        continue
    grp = "同lead" if bl == tl else "异lead"
    mp = main_pp(r)
    stats[o][grp].append((mp, gv(r, "PP.H3"), gv(r, "PP.H4")))

hdr = f"{'organ':10} {'grp':8} {'n':>5} {'%H3主导':>8} {'%H4主导':>8} {'medH3':>7} {'medH4':>7}"
print(hdr)
po = os.path.join(RES, "tissue_specific_fraction.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("organ\tgrp\tn\tpct_H3\tpct_H4\tmedian_PP_H3\tmedian_PP_H4\n")
    for o in ORGANS + ["ALL"]:
        for grp in ["同lead", "异lead"]:
            if o == "ALL":
                g = stats["kidney"][grp] + stats["colon"][grp] + stats["esophagus"][grp] + stats["atrium"][grp]
            else:
                g = stats[o][grp]
            if not g:
                continue
            n = len(g)
            h3 = sum(1 for m, _, _ in g if m == "H3") / n
            h4 = sum(1 for m, _, _ in g if m == "H4") / n
            a3 = sorted(x[1] for x in g if x[1] is not None)
            a4 = sorted(x[2] for x in g if x[2] is not None)
            m3 = a3[len(a3) // 2] if a3 else float("nan")
            m4 = a4[len(a4) // 2] if a4 else float("nan")
            print(f"{o:10} {grp:8} {n:>5} {100*h3:>7.1f}% {100*h4:>7.1f}% {m3:>7.3f} {m4:>7.3f}")
            fo.write(f"{o}\t{grp}\t{n}\t{h3:.6g}\t{h4:.6g}\t{m3:.6g}\t{m4:.6g}\n")
print(f"[saved] {po}")

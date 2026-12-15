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

blood = {r["gene_id"]: r["rsid"] for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv"))}
by_dec = defaultdict(lambda: defaultdict(list))
tpm_min = {}

for o in ORGANS:
    leads = {r["gene_id"]: r for r in rd(os.path.join(RES, f"gtexv10_{o}_leads.tsv"))}
    rows = []
    for r in rd(os.path.join(RES, "coloc_out", f"{o}_coloc_blood.tsv")):
        if r.get("note") != "ok":
            continue
        ns = gv(r, "nsnps")
        if ns is None or ns < MIN_SNPS:
            continue
        lf = leads.get(r["ensg"])
        if lf is None:
            continue
        tpm = gv(lf, "median_tpm")
        if tpm is None:
            continue
        bl = blood.get(r["ensg"])
        if bl is None:
            continue
        rows.append((tpm, lf["rsid"] == bl, main_pp(r) == "H3"))
    if not rows:
        continue
    tp = sorted(x[0] for x in rows)
    cuts = [tp[min(len(tp) - 1, int(len(tp) * q / 10.0))] for q in range(1, 10)]
    for tpm, same, h3 in rows:
        d = sum(1 for c in cuts if tpm > c)
        by_dec[d]["同lead" if same else "异lead"].append(h3)

po = os.path.join(RES, "power_stratified_contrast.tsv")
print(f"{'十分位':>7} {'同lead n':>9} {'同lead H3%':>11} {'异lead n':>9} {'异lead H3%':>11} {'差值':>8}")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("decile\tn_same\tpct_H3_same\tn_diff\tpct_H3_diff\tdiff\n")
    tot = {"ns": 0, "hs": 0, "nf": 0, "hf": 0}
    for d in range(10):
        s = by_dec[d]["同lead"]
        f = by_dec[d]["异lead"]
        if not s or not f:
            continue
        ps = sum(s) / len(s)
        pf = sum(f) / len(f)
        print(f"D{d+1:<6} {len(s):>9} {100*ps:>10.1f}% {len(f):>9} {100*pf:>10.1f}% {100*(pf-ps):>7.1f}pt")
        fo.write(f"D{d+1}\t{len(s)}\t{ps:.6g}\t{len(f)}\t{pf:.6g}\t{pf-ps:.6g}\n")
        tot["ns"] += len(s); tot["hs"] += sum(s); tot["nf"] += len(f); tot["hf"] += sum(f)
    ps = tot["hs"] / max(tot["ns"], 1)
    pf = tot["hf"] / max(tot["nf"], 1)
    print(f"\n合计: 同lead {tot['hs']}/{tot['ns']} = {100*ps:.1f}%   异lead {tot['hf']}/{tot['nf']} = {100*pf:.1f}%   差 {100*(pf-ps):.1f}pt")
    fo.write(f"ALL\t{tot['ns']}\t{ps:.6g}\t{tot['nf']}\t{pf:.6g}\t{pf-ps:.6g}\n")
print(f"[saved] {po}")

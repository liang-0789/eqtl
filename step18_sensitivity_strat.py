# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["colon", "esophagus"]

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

blood = {r["gene_id"]: r["rsid"] for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv"))}
out = []
for o in ORGANS:
    sp = os.path.join(RES, "coloc_out", f"{o}_sensitivity.tsv")
    if not os.path.exists(sp):
        print(f"[skip] {o}")
        continue
    rows = rd(sp)
    if not rows:
        continue
    h3cols = sorted([c for c in rows[0] if c.startswith("H3_")],
                    key=lambda c: float(c.split("_")[1]))
    tl = {r["gene_id"]: r["rsid"] for r in rd(os.path.join(RES, f"gtexv10_{o}_leads.tsv"))}
    sym2ensg = {}
    for r in rd(os.path.join(RES, f"step3_{o}_mr.tsv")):
        sym2ensg.setdefault(r["gene"], r["ensg"])
    print(f"\n===== {o} =====")
    print(f"{'p12':>10} {'同lead n':>9} {'同lead H3%':>11} {'异lead n':>9} {'异lead H3%':>11} {'差值':>8}")
    for c in h3cols:
        p12 = float(c.split("_")[1])
        gs, gf = [], []
        for r in rows:
            ensg = sym2ensg.get(r["gene"])
            if ensg is None:
                continue
            bl = blood.get(ensg)
            tlead = tl.get(ensg)
            if bl is None or tlead is None:
                continue
            v = gv(r, c)
            if v is None:
                continue
            (gs if bl == tlead else gf).append(v >= 0.8)
        if not gs or not gf:
            continue
        ps, pf = sum(gs) / len(gs), sum(gf) / len(gf)
        print(f"{p12:>10.0e} {len(gs):>9} {100*ps:>10.1f}% {len(gf):>9} {100*pf:>10.1f}% {100*(pf-ps):>7.1f}pt")
        out.append((o, f"{p12:.0e}", len(gs), ps, len(gf), pf, pf - ps))

po = os.path.join(RES, "sensitivity_stratified.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("organ\tp12\tn_same\tpct_H3_same\tn_diff\tpct_H3_diff\tdiff\n")
    for r in out:
        fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6g}\t{r[4]}\t{r[5]:.6g}\t{r[6]:.6g}\n")
print(f"\n[saved] {po}")

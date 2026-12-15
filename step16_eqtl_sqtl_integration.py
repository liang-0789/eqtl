# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv
from collections import defaultdict
from scipy.stats import fisher_exact

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]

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
out = []
for o in ORGANS:
    qp = os.path.join(RES, "coloc_out", f"{o}_eqtl_vs_sqtl.tsv")
    if not os.path.exists(qp):
        print(f"[skip] {o}: 无 eQTL-vs-sQTL 结果")
        continue
    q = {r["gene"]: main_pp(r) for r in rd(qp) if r.get("note") == "ok"}
    m = {}
    for r in rd(os.path.join(RES, f"step3_{o}_mr.tsv")):
        m[r["ensg"]] = (str(r["sign_disc"]).strip().lower() in ("true", "1", "yes"),
                        gv(r, "z_blood"), gv(r, "z_tissue"), r["rsid"])
    leads = {r["gene_id"]: r["rsid"] for r in rd(os.path.join(RES, f"gtexv10_{o}_leads.tsv"))}

    tab = defaultdict(int)
    tab_hc = defaultdict(int)
    for g, mp in q.items():
        if g not in m:
            continue
        disc, zb, zt, rsid = m[g]
        isH3 = (mp == "H3")
        tab[(isH3, disc)] += 1
        if zb is not None and zt is not None and zb >= 10 and zt >= 10:
            tab_hc[(isH3, disc)] += 1

    def report(tab, tag):
        a = tab[(True, True)]; b = tab[(True, False)]
        c = tab[(False, True)]; d = tab[(False, False)]
        if (a + b) == 0 or (c + d) == 0:
            print(f"  {tag}: 样本不足")
            return None
        orr, p = fisher_exact([[a, b], [c, d]])
        pr_h3 = a / (a + b)
        pr_ot = c / (c + d)
        print(f"  {tag}: eQTL-sQTL H3 中错位率 {a}/{a+b}={100*pr_h3:.1f}%  |  "
              f"非H3 中错位率 {c}/{c+d}={100*pr_ot:.1f}%  |  OR={orr:.2f}  p={p:.3g}  n={a+b+c+d}")
        return (tag, a, b, c, d, orr, p)

    print(f"\n===== {o} =====")
    r1 = report(tab, "全部")
    r2 = report(tab_hc, "高置信(zb>=10 & zt>=10)")
    for r in (r1, r2):
        if r:
            out.append((o,) + r)

po = os.path.join(RES, "eqtl_sqtl_integration.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("organ\tstratum\tn_H3_disc\tn_H3_conc\tn_nonH3_disc\tn_nonH3_conc\todds_ratio\tp_fisher\n")
    for r in out:
        fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]:.6g}\t{r[7]:.6g}\n")
print(f"\n[saved] {po}")

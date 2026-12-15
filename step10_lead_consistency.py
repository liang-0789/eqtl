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

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def corr(xs, ys):
    n = len(xs)
    if n < 10:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    cov = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sx = sum((a - mx) ** 2 for a in xs) ** 0.5
    sy = sum((b - my) ** 2 for b in ys) ** 0.5
    return cov / (sx * sy) if sx * sy else None

def main_pp(r):
    v = {k: (gv(r, k) or 0.0) for k in ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]}
    m = max(v.values())
    for k in ["PP.H4", "PP.H3", "PP.H2", "PP.H1", "PP.H0"]:
        if v[k] == m:
            return k.replace("PP.", "")
    return "?"

rows_out = []
print(f"{'organ':10} {'组':22} {'n':>5} {'两端argmax同变异%':>18} {'med|corr|':>10}")
for o in ORGANS:
    p = os.path.join(RES, "coloc_input", f"{o}_coloc_input.tsv")
    co = {r["gene"]: r for r in rd(os.path.join(RES, "coloc_out", f"{o}_coloc_blood.tsv"))}
    bg = defaultdict(list)
    for r in rd(p):
        bg[r["gene"]].append(r)

    buckets = defaultdict(list)
    for g, v in bg.items():
        cr = co.get(g)
        if cr is None:
            continue
        xs = [gv(x, "beta_b") or 0.0 for x in v]
        ys = [gv(x, "beta_t") or 0.0 for x in v]
        c = corr(xs, ys)
        if c is None:
            continue
        ib = max(range(len(v)), key=lambda k: abs(xs[k]))
        it = max(range(len(v)), key=lambda k: abs(ys[k]))
        same = (v[ib]["snp"] == v[it]["snp"])
        mp = main_pp(cr)
        key = ("corr<-0.3" if c < -0.3 else ("corr>0.3" if c > 0.3 else "-0.3~0.3"), mp)
        buckets[key].append((same, abs(c)))

    for key in [("corr<-0.3", "H4"), ("corr<-0.3", "H3"),
                ("-0.3~0.3", "H4"), ("-0.3~0.3", "H3"),
                ("corr>0.3", "H4"), ("corr>0.3", "H3")]:
        g = buckets.get(key)
        if not g:
            continue
        n = len(g)
        sm = sum(1 for s, _ in g if s) / n
        mc = sorted(x[1] for x in g)[n // 2]
        tag = f"{key[0]} | 主后验={key[1]}"
        print(f"{o:10} {tag:22} {n:>5} {100*sm:>17.1f}% {mc:>10.3f}")
        rows_out.append((o, key[0], key[1], n, sm, mc))

po = os.path.join(RES, "lead_consistency.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("organ\tcorr_bin\tmain_posterior\tn\tfrac_same_argmax\tmedian_abs_corr\n")
    for r in rows_out:
        fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.6g}\t{r[5]:.6g}\n")
print(f"[saved] {po}")

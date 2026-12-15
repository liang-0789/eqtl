# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import math
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
ORGANS = ["blood", "kidney", "colon", "esophagus", "atrium"]
N_BY_ORGAN = {"kidney": 103, "colon": 418, "esophagus": 614, "atrium": 459, "blood": 800}
LAYERS = ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]
BINS = ["<0.1", "0.1-0.5", ">=0.5"]
LOW, HIGH = "<0.1", ">=0.5"
Z_WEAK = 5.0
GWS = 5e-8

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def load_leads(organ):
    
    p = os.path.join(RES, f"gtexv10_{organ}_leads.tsv")
    if not os.path.exists(p):
        print(f"  [warn] 缺 leads 文件: {p}")
        return {}
    d = {}
    for r in rd(p):
        b, s = gv(r, "beta"), gv(r, "se")
        z = abs(b / s) if (b is not None and s) else None
        d[r["gene_id"]] = {"rsid": r.get("rsid", ""), "z": z,
                           "maf": gv(r, "maf"), "tpm": gv(r, "median_tpm"),
                           "p": gv(r, "pvalue")}
    return d

def fisher2(a, b, c, d):
    
    n = a + b + c + d
    r1, c1 = a + b, a + c
    if n == 0 or r1 == 0 or r1 == n or c1 == 0 or c1 == n:
        return float("nan")

    def p(x):
        return comb(r1, x) * comb(n - r1, c1 - x) / comb(n, c1)
    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    p0 = p(a)
    return min(1.0, sum(p(x) for x in range(lo, hi + 1) if p(x) <= p0 * (1 + 1e-9)))

def cat_trend(bins):
    
    N = sum(n for n, _ in bins)
    R = sum(h for _, h in bins)
    if N == 0 or R == 0 or R == N or len(bins) < 2:
        return float("nan"), float("nan")
    x = list(range(len(bins)))
    sx = sum(ni * xi for (ni, _), xi in zip(bins, x))
    T = sum(xi * (hi - ni * R / N) for (ni, hi), xi in zip(bins, x))
    V = ((R / N) * (1 - R / N) *
         (N * sum(ni * xi * xi for (ni, _), xi in zip(bins, x)) - sx * sx) / (N - 1))
    if V <= 0:
        return float("nan"), float("nan")
    z = T / math.sqrt(V)
    return z, math.erfc(abs(z) / math.sqrt(2))

def main():
    leads = {o: load_leads(o) for o in ORGANS}
    pairs = [r for r in rd(os.path.join(RES, "lead_ld_coloc_pairs.tsv"))
             if r.get("nsnps_ok") == "YES"]

    recs = []
    miss_rsid = miss_z = 0
    for r in pairs:
        lay, pr = r["layer"], r["pair"]
        if "_vs_" not in pr:
            continue
        oa, ob = pr.split("_vs_")
        la = leads.get(oa, {}).get(r["gene"])
        lb = leads.get(ob, {}).get(r["gene"])
        if not la or not lb:
            miss_rsid += 1
            continue
        if la["rsid"] != r["rsid_a"] or lb["rsid"] != r["rsid_b"]:
            miss_rsid += 1
            continue
        za, zb = la["z"], lb["z"]
        if za is None or zb is None:
            miss_z += 1
            continue
        tps = [t for t in (la["tpm"], lb["tpm"]) if t is not None]
        recs.append({"layer": lay, "pair": pr, "gene": r["gene"], "r2": float(r["r2"]),
                     "ld_bin": r["ld_bin"], "pp": r["main_pp"],
                     "za": za, "zb": zb, "zmin": min(za, zb),
                     "tpm_min": min(tps) if tps else None,
                     "gws": (la["p"] is not None and la["p"] < GWS and
                             lb["p"] is not None and lb["p"] < GWS)})
    print(f"[load] pairs={len(pairs):,}  可用={len(recs):,}  "
          f"lead 不匹配={miss_rsid}  z 缺失={miss_z}")
    n_gws = sum(1 for x in recs if x["gws"])
    print(f"[check] 两臂 lead 均达全基因组显著(p<5e-8): {n_gws:,}/{len(recs):,} "
          f"({100*n_gws/max(len(recs),1):.2f}%)")

    po = os.path.join(RES, "power_ld_sensitivity.tsv")
    pt = os.path.join(RES, "power_ld_sensitivity_tests.tsv")
    dec_rows = []
    test_rows = []
    print(f"\n{'层':<24}{'十分位':>6}{'zmin范围':>18}{'n_low':>7}{'H3_low':>9}"
          f"{'n_high':>8}{'H3_high':>9}{'差':>8}{'Fisher p':>12}")
    for lay in LAYERS:
        sub = [x for x in recs if x["layer"] == lay]
        if len(sub) < 50:
            continue
        zs = sorted(x["zmin"] for x in sub)
        cuts = [zs[min(len(zs) - 1, int(len(zs) * q / 10.0))] for q in range(1, 10)]

        def dec_of(v):
            return sum(1 for c in cuts if v > c)

        by = defaultdict(lambda: defaultdict(list))
        for x in sub:
            by[dec_of(x["zmin"])][x["ld_bin"]].append(x)

        for d in range(10):
            g = by[d]
            cells = {}
            for b in BINS:
                v = g.get(b, [])
                h3 = sum(1 for x in v if x["pp"] == "H3")
                h4 = sum(1 for x in v if x["pp"] == "H4")
                cells[b] = (len(v), h3, h4)
                dec_rows.append((lay, f"D{d+1}", b, len(v), h3, h4))
            nl, hl, _ = cells[LOW]
            nh, hh, _ = cells[HIGH]
            fp = fisher2(hl, nl - hl, hh, nh - hh) if (nl and nh) else float("nan")
            zr = [x["zmin"] for x in sub if dec_of(x["zmin"]) == d]
            zlo, zhi = min(zr), max(zr)
            test_rows.append((lay, f"D{d+1}", nl, hl, nh, hh, fp))
            pl = f"{100*hl/nl:.1f}%" if nl else "  -  "
            ph = f"{100*hh/nh:.1f}%" if nh else "  -  "
            print(f"{lay:<24}{'D'+str(d+1):>6}{f'{zlo:.1f}-{zhi:.1f}':>18}{nl:>7}{pl:>9}"
                  f"{nh:>8}{ph:>9}{(hl/nl-hh/nh if nl and nh else float('nan')):>8.3f}"
                  f"{fp:>12.3g}")
        v1, v10 = by[0].get(LOW, []), by[9].get(LOW, [])
        nl = len(v1)
        hl = sum(1 for x in v1 if x["pp"] == "H3")
        nh = len(v10)
        hh = sum(1 for x in v10 if x["pp"] == "H3")
        if nl and nh:
            p_d1d10 = fisher2(hl, nl - hl, hh, nh - hh)
            print(f"  >> {lay}: D1 vs D10 (仅 r²<0.1 箱) H3 {hl}/{nl} vs {hh}/{nh}  "
                  f"Fisher p={p_d1d10:.3g}")
            test_rows.append((lay, "D1_vs_D10", nl, hl, nh, hh, p_d1d10))

    with open(po, "w", encoding="utf-8") as f:
        f.write("layer\tdecile\tld_bin\tn\tn_H3\tn_H4\n")
        for r in dec_rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    with open(pt, "w", encoding="utf-8") as f:
        f.write("layer\tdecile\tn_lowLD\tn_lowLD_H3\tn_highLD\tn_highLD_H3\tfisher_p\n")
        for r in test_rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"\n[saved] {po}\n[saved] {pt}")

    pr_out = os.path.join(RES, "power_ld_sensitivity_restricted.tsv")
    print(f"\n===== RESTRICTED: 仅保留两臂 |z|>={Z_WEAK} 的对 =====")
    with open(pr_out, "w", encoding="utf-8") as f:
        f.write("layer\tld_bin\tn\tn_H3\tpct_H3\tn_H4\tpct_H4\n")
        for lay in LAYERS:
            sub = [x for x in recs if x["layer"] == lay and x["zmin"] >= Z_WEAK]
            for b in BINS:
                v = [x for x in sub if x["ld_bin"] == b]
                h3 = sum(1 for x in v if x["pp"] == "H3")
                h4 = sum(1 for x in v if x["pp"] == "H4")
                n = len(v)
                f.write(f"{lay}\t{b}\t{n}\t{h3}\t{h3/n if n else float('nan'):.6g}\t"
                        f"{h4}\t{h4/n if n else float('nan'):.6g}\n")
            vl = [x for x in sub if x["ld_bin"] == LOW]
            vh = [x for x in sub if x["ld_bin"] == HIGH]
            hl, nl = sum(1 for x in vl if x["pp"] == "H3"), len(vl)
            hh, nh = sum(1 for x in vh if x["pp"] == "H3"), len(vh)
            p = fisher2(hl, nl - hl, hh, nh - hh) if (nl and nh) else float("nan")
            print(f"  {lay:<24} r²<0.1: {hl}/{nl} = {100*hl/max(nl,1):.1f}%   "
                  f"r²>=0.5: {hh}/{nh} = {100*hh/max(nh,1):.1f}%    Fisher p={p:.3g}")
    print(f"[saved] {pr_out}")

if __name__ == "__main__":
    from math import comb
    main()

# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def is_pal(a, b):
    return {a.upper(), b.upper()} in ({"A", "T"}, {"C", "G"})

def is_disc(r):
    return str(r.get("sign_disc", "")).strip().lower() in ("true", "1", "yes")

def load_organ(o):
    
    lead = {}
    lp = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
    if os.path.exists(lp):
        for r in rd(lp):
            lead[r["gene_id"]] = r
    rows = []
    for r in rd(os.path.join(RES, f"step3_{o}_mr.tsv")):
        lf = lead.get(r["ensg"])
        r["_maf"] = gv(lf, "maf") if lf else None
        r["_pal"] = is_pal(lf["ref"], lf["alt"]) if lf else None
        rows.append(r)
    return rows

def apply_filters(rows, f):
    out = []
    for r in rows:
        zb, zt = gv(r, "z_blood"), gv(r, "z_tissue")
        if zb is None or zt is None:
            continue
        if f >= 1 and zb < 10:
            continue
        if f >= 2 and zt < 10:
            continue
        if f >= 3 and (r["_maf"] is None or r["_maf"] < 0.05):
            continue
        if f >= 4 and r["_pal"]:
            continue
        out.append(r)
    return out

def rate(rows):
    n = len(rows)
    d = sum(1 for r in rows if is_disc(r))
    return n, d, (d / n if n else float("nan"))

def main():
    blood_lead = {}
    bp = os.path.join(RES, "gtexv10_blood_leads.tsv")
    if os.path.exists(bp):
        for r in rd(bp):
            blood_lead[r["gene_id"]] = r["rsid"]

    out = []
    pooled = {f: [] for f in range(5)}
    print(f"{'organ':10} {'tier':>4} {'n':>6} {'disc':>6} {'disc%':>8}")
    for o in ORGANS:
        rows = load_organ(o)
        for f in range(5):
            sel = apply_filters(rows, f)
            pooled[f] += sel
            n, d, rt = rate(sel)
            if n:
                print(f"{o:10} {'F'+str(f):>4} {n:>6} {d:>6} {100*rt:>7.2f}%")
            out.append((o, f"F{f}", n, d, rt))

    print("\n=== 合并四器官 ===")
    for f in range(5):
        n, d, rt = rate(pooled[f])
        print(f"F{f}: n={n:>6}  disc={d:>5}  {100*rt:>6.2f}%")
        out.append(("ALL", f"F{f}", n, d, rt))

    print("\n=== F4(最严) 上的 同/异 lead 分层 ===")
    for grp, want in [("同lead", True), ("异lead", False)]:
        sel = []
        for r in pooled[4]:
            bl = blood_lead.get(r["ensg"])
            if bl is None:
                continue
            if (r["rsid"] == bl) == want:
                sel.append(r)
        n, d, rt = rate(sel)
        print(f"  {grp}: n={n:>5}  disc={d:>4}  {100*rt:>6.2f}%")
        out.append(("ALL_F4", grp, n, d, rt))

    same_n = next(x[2] for x in out if x[0] == "ALL_F4" and x[1] == "同lead")
    diff_n = next(x[2] for x in out if x[0] == "ALL_F4" and x[1] == "异lead")
    same_d = next(x[3] for x in out if x[0] == "ALL_F4" and x[1] == "同lead")
    diff_d = next(x[3] for x in out if x[0] == "ALL_F4" and x[1] == "异lead")
    print(f"\n  错位来源: 异lead 贡献 {diff_d}/{same_d+diff_d} = {diff_d/max(same_d+diff_d,1):.3f}")

    po = os.path.join(RES, "tier_filter_discordance.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("organ\ttier\tn\tn_disc\tdisc_rate\n")
        for o, t, n, d, rt in out:
            fo.write(f"{o}\t{t}\t{n}\t{d}\t{rt:.6g}\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

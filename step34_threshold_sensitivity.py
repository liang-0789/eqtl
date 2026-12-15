# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, csv, gzip, math

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
DKD = _paths.DKD
EGFR = os.path.join(DKD, "coloc", "stanzick_egfr.txt.gz")
AFCACHE = os.path.join(_paths.REF, "egfr_af_cache.tsv")
ORGANS = ["kidney", "colon", "esophagus", "atrium"]

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        v = float(r[k])
        return v if math.isfinite(v) else None
    except Exception:
        return None

def is_pal(a, b):
    return {a.upper(), b.upper()} in ({"A", "T"}, {"C", "G"})

def load_leads(o):
    d = {}
    for r in rd(os.path.join(RES, f"gtexv10_{o}_leads.tsv")):
        d[r["gene_id"]] = r
    return d

def load_af(need):
    
    if os.path.exists(AFCACHE):
        d = {}
        for r in rd(AFCACHE):
            d[r["rsid"]] = float(r["freq1"])
        if len(need - set(d)) == 0:
            print(f"[AF cache] {len(d):,} rsid", flush=True)
            return d
    d = {}
    with gzip.open(EGFR, "rt", encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        i_r, i_f = ix["RSID"], ix["Freq1"]
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= i_f:
                continue
            if fl[i_r] in need:
                try:
                    d[fl[i_r]] = float(fl[i_f])
                except Exception:
                    pass
    with open(AFCACHE, "w", encoding="utf-8") as fo:
        fo.write("rsid\tfreq1\n")
        for k, v in d.items():
            fo.write(f"{k}\t{v:.6g}\n")
    print(f"[AF cache built] {len(d):,} rsid", flush=True)
    return d

def build(af):
    blood_lead = {}
    for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv")):
        blood_lead[r["gene_id"]] = r["rsid"]
    out = []
    for o in ORGANS:
        leads = load_leads(o)
        for r in rd(os.path.join(RES, f"step3_{o}_mr.tsv")):
            zb, zt = gv(r, "z_blood"), gv(r, "z_tissue")
            if zb is None or zt is None:
                continue
            lf = leads.get(r["ensg"])
            maf = gv(lf, "maf") if lf else None
            pal = is_pal(lf["ref"], lf["alt"]) if lf else None
            bq_t = abs(gv(lf, "beta")) if lf and gv(lf, "beta") is not None else None
            f1 = af.get(r["rsid"])
            nb = gv(r, "n_blood")
            bq_b = None
            if f1 is not None and nb:
                p = min(max(f1, 1e-4), 1 - 1e-4)
                se_q = 1.0 / math.sqrt(2 * p * (1 - p) * nb)
                bq_b = zb * se_q
            bl = blood_lead.get(r["ensg"])
            same = None if bl is None else (r["rsid"] == bl)
            disc = str(r.get("sign_disc", "")).strip().lower() in ("true", "1", "yes")
            out.append(dict(organ=o, disc=disc,
                            zb=zb, zt=zt, bq_b=bq_b, bq_t=bq_t, maf=maf, pal=pal,
                            q=gv(r, "q_diff"), same=same))
    return out

def select(rows, mode, zt, qthr=None, bthr=None, f4=False):
    out = []
    for r in rows:
        mn, mx = min(r["zb"], r["zt"]), max(r["zb"], r["zt"])
        if mode == "both":
            if mn < zt:
                continue
        elif mode == "either":
            if mx < zt:
                continue
        elif mode == "one-sided":
            if not (mn < zt <= mx):
                continue
        if qthr is not None and (r["q"] is None or r["q"] >= qthr):
            continue
        if bthr is not None:
            if r["bq_b"] is None or r["bq_t"] is None or r["bq_b"] < bthr or r["bq_t"] < bthr:
                continue
        if f4:
            if r["maf"] is None or r["maf"] < 0.05 or r["pal"]:
                continue
        out.append(r)
    return out

def stat(sel):
    n = len(sel)
    d = sum(1 for r in sel if r["disc"])
    cls = [r for r in sel if r["same"] is not None]
    nc = len(cls)
    dc = sum(1 for r in cls if r["disc"])
    s = [r for r in cls if r["same"]]
    f = [r for r in cls if not r["same"]]
    ds = sum(1 for r in s if r["disc"])
    df = sum(1 for r in f if r["disc"])
    share = (df / dc) if dc else float("nan")
    return dict(n=n, disc=d, rate=(d / n if n else float("nan")),
                n_cls=nc, disc_cls=dc, n_same=len(s), n_diff=len(f),
                disc_same=ds, disc_diff=df,
                rate_same=(ds / len(s) if s else float("nan")),
                rate_diff=(df / len(f) if f else float("nan")), diff_share=share)

def main():
    need = set()
    for o in ORGANS:
        for r in rd(os.path.join(RES, f"step3_{o}_mr.tsv")):
            need.add(r["rsid"])
    af = load_af(need)
    rows = build(af)
    print(f"[pairs] {len(rows):,}", flush=True)

    schemes = []
    for t in [0.0, 3.0, 5.0, 5.45, 8.0, 10.0, 15.0]:
        schemes.append((f"both|z|>={t:g}", "both", t, None, None, False))
        if t > 0:
            schemes.append((f"either|z|>={t:g}", "either", t, None, None, False))
            schemes.append((f"one-sided|z|>={t:g}", "one-sided", t, None, None, False))
    schemes += [
        ("both|z|>=5.45 & q<0.05", "both", 5.45, 0.05, None, False),
        ("both|z|>=10 & q<0.05", "both", 10.0, 0.05, None, False),
        ("both|z|>=5.45 & |bq|>=0.05", "both", 5.45, None, 0.05, False),
        ("both|z|>=5.45 & |bq|>=0.10", "both", 5.45, None, 0.10, False),
        ("both|z|>=5.45 & |bq|>=0.20", "both", 5.45, None, 0.20, False),
        ("F4 (both|z|>=10, MAF>=0.05, non-pal)", "both", 10.0, None, None, True),
        ("F4 & q<0.05", "both", 10.0, 0.05, None, True),
    ]

    hdr = ["scheme", "mode", "z_thr", "q_thr", "beta_thr", "organ",
           "n", "n_disc", "disc_rate", "n_classified", "n_disc_classified",
           "n_same_lead", "n_diff_lead", "disc_same", "disc_diff",
           "rate_same", "rate_diff", "diff_share"]
    out = []
    print(f"{'scheme':42} {'organ':6} {'n':>6} {'disc':>5} {'rate%':>6} {'same%':>6} {'diff%':>6} {'share':>6}")
    for (name, mode, zt, qthr, bthr, f4) in schemes:
        sel = select(rows, mode, zt, qthr, bthr, f4)
        for org in ORGANS + ["ALL"]:
            ss = sel if org == "ALL" else [r for r in sel if r["organ"] == org]
            if not ss:
                continue
            st = stat(ss)
            out.append([name, mode, f"{zt:g}", "" if qthr is None else f"{qthr:g}",
                        "" if bthr is None else f"{bthr:g}", org,
                        st["n"], st["disc"], f"{100*st['rate']:.2f}", st["n_cls"],
                        st["disc_cls"], st["n_same"], st["n_diff"],
                        st["disc_same"], st["disc_diff"],
                        f"{100*st['rate_same']:.2f}", f"{100*st['rate_diff']:.2f}",
                        f"{100*st['diff_share']:.2f}"])
            if org == "ALL":
                print(f"{name:42} {org:6} {st['n']:>6} {st['disc']:>5} "
                      f"{100*st['rate']:>6.2f} {100*st['rate_same']:>6.2f} "
                      f"{100*st['rate_diff']:>6.2f} {100*st['diff_share']:>6.3f}", flush=True)

    po = os.path.join(RES, "threshold_sensitivity.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("\t".join(hdr) + "\n")
        for r in out:
            fo.write("\t".join(str(x) for x in r) + "\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip
import csv

import numpy as np

DKD = _paths.DKD
RES = _paths.RES
EQTLGEN = os.path.join(DKD, "coloc", "eqtlgen_cis_significant.txt.gz")
BASE = os.path.join(RES, "crosscohort_blood_swap.tsv")
OUT = os.path.join(RES, "crosscohort_blood_swap_stratified.tsv")

ORGANS = ["kidney", "colon", "esophagus", "atrium"]
Z_MAX = 100.0
Z_STRONG = 10.0
GWS = 5e-8

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def comp(s):
    return "".join(COMP.get(c, c) for c in s)

def harmonize(alt, ref, target):
    if not alt or not ref or not target:
        return None
    if target == alt:
        return 1.0
    if target == ref:
        return -1.0
    if target == comp(alt):
        return -1.0
    if target == comp(ref):
        return 1.0
    return None

def is_palindromic(ref, alt):
    return {ref, alt} in ({"A", "T"}, {"C", "G"})

def rd(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def num(x, default=np.nan):
    try:
        return float(x)
    except Exception:
        return default

def load_leads(path):
    d = {}
    for r in rd(path):
        g = (r.get("gene_id") or "").strip()
        s = (r.get("rsid") or "").strip()
        if not g or not s:
            continue
        d[g] = dict(rsid=s, beta=num(r["beta"]), p=num(r["pvalue"]),
                    ref=(r["ref"] or "").upper(), alt=(r["alt"] or "").upper())
    return d

blood_leads = load_leads(os.path.join(RES, "gtexv10_blood_leads.tsv"))
organ_leads = {o: load_leads(os.path.join(RES, f"gtexv10_{o}_leads.tsv"))
               for o in ORGANS}
print(f"[leads] blood={len(blood_leads):,}  "
      + "  ".join(f"{o}={len(organ_leads[o]):,}" for o in ORGANS), flush=True)

need = {(g, v["rsid"]) for g, v in blood_leads.items()}
rsids = {v["rsid"] for v in blood_leads.values()}
eg = {}
n_zfilt = 0
with gzip.open(EQTLGEN, "rt", encoding="utf-8", errors="replace") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    i_snp, i_a1, i_a2 = ix["SNP"], ix["AssessedAllele"], ix["OtherAllele"]
    i_z, i_g, i_n = ix["Zscore"], ix["Gene"], ix["NrSamples"]
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= i_n:
            continue
        snp = fl[i_snp]
        if snp not in rsids:
            continue
        key = (fl[i_g].split(".")[0], snp)
        if key not in need:
            continue
        try:
            z = float(fl[i_z])
        except Exception:
            continue
        if not np.isfinite(z) or abs(z) > Z_MAX:
            n_zfilt += 1
            continue
        if key not in eg or abs(z) > abs(eg[key]["z"]):
            eg[key] = dict(z=z, a1=fl[i_a1].upper(), a2=fl[i_a2].upper())
print(f"[eQTLGen] matched={len(eg):,}  Zfilt={n_zfilt}", flush=True)

def newbox():
    return dict(n=0, conc=0)

def put(box, conc):
    box["n"] += 1
    if conc:
        box["conc"] += 1

def pct(a, b):
    return 100.0 * a / b if b else float("nan")

rows = []

def emit(block, organ, stratum, box, note):
    rows.append(dict(block=block, organ=organ, stratum=stratum,
                     n=box["n"], concordant=box["conc"],
                     discordant=box["n"] - box["conc"],
                     concordance_pct=pct(box["conc"], box["n"]),
                     discordance_pct=pct(box["n"] - box["conc"], box["n"]),
                     notes=note))

strata = {k: newbox() for k in ("all", "z10", "zlt10", "nonpal", "pal")}
for g, v in blood_leads.items():
    b = eg.get((g, v["rsid"]))
    if b is None:
        continue
    f = harmonize(v["alt"], v["ref"], b["a1"])
    if f is None:
        continue
    beta_h = v["beta"] * f
    conc = (beta_h > 0) == (b["z"] > 0)
    pal = is_palindromic(v["ref"], v["alt"])
    put(strata["all"], conc)
    put(strata["z10"] if abs(b["z"]) >= Z_STRONG else strata["zlt10"], conc)
    put(strata["pal"] if pal else strata["nonpal"], conc)

emit("A3_eQTLGen_vs_GTExblood", "blood(all genes)", "all", strata["all"],
     "all harmonizable (gene,snp)")
emit("A3_eQTLGen_vs_GTExblood", "blood(all genes)", "absZ>=10", strata["z10"],
     "eQTLGen |Z|>=10")
emit("A3_eQTLGen_vs_GTExblood", "blood(all genes)", "absZ<10", strata["zlt10"],
     "eQTLGen |Z|<10")
emit("A3_eQTLGen_vs_GTExblood", "blood(all genes)", "non-palindromic",
     strata["nonpal"], "non-palindromic sites")
emit("A3_eQTLGen_vs_GTExblood", "blood(all genes)", "palindromic", strata["pal"],
     "palindromic sites")

for org in ORGANS:
    boxes = {k: newbox() for k in ("all", "f4", "nonf4", "nonpal")}
    for r in rd(os.path.join(RES, f"step3_{org}_mr.tsv")):
        ensg = (r.get("ensg") or "").strip()
        rsid = (r.get("rsid") or "").strip()
        bl = blood_leads.get(ensg)
        if bl is None or bl["rsid"] != rsid:
            continue
        try:
            disc = str(r["sign_disc"]).strip().lower() in ("true", "1")
        except Exception:
            continue
        conc = not disc
        pal = is_palindromic(bl["ref"], bl["alt"])
        zb, zt = num(r.get("z_blood")), num(r.get("z_tissue"))
        f4 = bool(np.isfinite(zb) and np.isfinite(zt)
                  and abs(zb) >= Z_STRONG and abs(zt) >= Z_STRONG)
        put(boxes["all"], conc)
        put(boxes["f4"] if f4 else boxes["nonf4"], conc)
        if not pal:
            put(boxes["nonpal"], conc)

    emit("A4_eQTLGen_arm", org, "all", boxes["all"], "shared lead; = sign_disc")
    emit("A4_eQTLGen_arm", org, "F4+ (both |z|>=10)", boxes["f4"],
         "shared lead; |z_blood|>=10 and |z_tissue|>=10")
    emit("A4_eQTLGen_arm", org, "non-F4+", boxes["nonf4"],
         "shared lead; at least one arm |z|<10")
    emit("A4_eQTLGen_arm", org, "non-palindromic", boxes["nonpal"],
         "shared lead; non-palindromic sites")

for org in ORGANS:
    boxes = {k: newbox() for k in ("all", "gws", "ngws", "nonpal")}
    for ensg, ov in organ_leads[org].items():
        bv = blood_leads.get(ensg)
        if bv is None or bv["rsid"] != ov["rsid"]:
            continue
        f = harmonize(bv["alt"], bv["ref"], ov["alt"])
        if f is None:
            continue
        b_h = bv["beta"] * f
        conc = (b_h > 0) == (ov["beta"] > 0)
        pal = is_palindromic(bv["ref"], bv["alt"])
        gws = ov["p"] < GWS if np.isfinite(ov["p"]) else False
        put(boxes["all"], conc)
        put(boxes["gws"] if gws else boxes["ngws"], conc)
        if not pal:
            put(boxes["nonpal"], conc)

    emit("A4_GTExblood_arm", org, "all", boxes["all"],
         "GTEx-only shared lead; blood beta harm. to organ alt vs organ beta")
    emit("A4_GTExblood_arm", org, "organ lead p<5e-8", boxes["gws"],
         "GTEx-only shared lead; organ lead genome-wide significant")
    emit("A4_GTExblood_arm", org, "organ lead p>=5e-8", boxes["ngws"],
         "GTEx-only shared lead; organ lead not genome-wide significant")
    emit("A4_GTExblood_arm", org, "non-palindromic", boxes["nonpal"],
         "GTEx-only shared lead; non-palindromic sites")

base = {}
for r in rd(BASE):
    base[(r["block"], r["organ"])] = (int(float(r["n"])), float(r["concordance_pct"]))

problems = []
for r in rows:
    if r["stratum"] != "all":
        continue
    kb = (r["block"], r["organ"])
    if kb not in base:
        continue
    bn, bp = base[kb]
    if bn != r["n"]:
        problems.append(f"n mismatch {kb}: step32={bn} step33={r['n']}")
    if abs(bp - r["concordance_pct"]) > 0.005:
        problems.append(f"pct mismatch {kb}: step32={bp:.4f} "
                        f"step33={r['concordance_pct']:.4f}")

cols = ["block", "organ", "stratum", "n", "concordant", "discordant",
        "concordance_pct", "discordance_pct", "notes"]
with open(OUT, "w", encoding="utf-8") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        out = []
        for c in cols:
            v = r[c]
            out.append("" if isinstance(v, float) and np.isnan(v) else
                       (f"{v:.4f}" if isinstance(v, float) else str(v)))
        fo.write("\t".join(out) + "\n")

print("\n===== stratified =====")
cur = None
for r in rows:
    tag = (r["block"], r["organ"])
    if tag != cur:
        print(f"\n[{r['block']}] {r['organ']}")
        cur = tag
    print(f"  {r['stratum']:<24} n={r['n']:<6} "
          f"conc={r['concordance_pct']:6.2f}%  disc={r['discordance_pct']:5.2f}%")

print("\n[check] baseline reproduction")
if problems:
    for p in problems:
        print("  FAIL", p)
    print("[check] FAILED")
    sys.exit(1)
print("  PASS  all-stratum values match step32 exactly")
print(f"[saved] {OUT}")

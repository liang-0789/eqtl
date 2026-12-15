# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip

import numpy as np

DKD = _paths.DKD
OUTDIR = _paths.RES
EQTLGEN = os.path.join(DKD, "coloc", "eqtlgen_cis_significant.txt.gz")
EGFR = os.path.join(DKD, "coloc", "stanzick_egfr.txt.gz")

ORGANS = ["kidney", "colon", "esophagus", "atrium"]
Z_MAX = 100.0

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

def tl(path):
    with open(path, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) < len(hdr):
                continue
            yield ix, fl

blood_leads = {}
with open(os.path.join(OUTDIR, "gtexv10_blood_leads.tsv"), encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["alt"]:
            continue
        g, r = fl[ix["gene_id"]], fl[ix["rsid"]]
        if not g or not r:
            continue
        try:
            blood_leads[g] = dict(rsid=r, beta=float(fl[ix["beta"]]),
                                  ref=fl[ix["ref"]].upper(), alt=fl[ix["alt"]].upper())
        except Exception:
            continue
print(f"[GTEx blood] genes={len(blood_leads):,}", flush=True)

organ_leads = {}
for org in ORGANS:
    d = {}
    p = os.path.join(OUTDIR, f"gtexv10_{org}_leads.tsv")
    with open(p, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["alt"]:
                continue
            g, r = fl[ix["gene_id"]], fl[ix["rsid"]]
            if not g or not r:
                continue
            try:
                d[g] = dict(rsid=r, beta=float(fl[ix["beta"]]),
                            ref=fl[ix["ref"]].upper(), alt=fl[ix["alt"]].upper())
            except Exception:
                continue
    organ_leads[org] = d
    print(f"[GTEx {org}] genes={len(d):,}", flush=True)

need_pairs = set()
blood_rsids = set()
for ensg, v in blood_leads.items():
    need_pairs.add((ensg, v["rsid"]))
    blood_rsids.add(v["rsid"])

blood = {}
n_zfilter = 0
with gzip.open(EQTLGEN, "rt", encoding="utf-8", errors="replace") as f:
    h = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(h)}
    i_snp, i_a1, i_a2 = ix["SNP"], ix["AssessedAllele"], ix["OtherAllele"]
    i_z, i_g, i_n = ix["Zscore"], ix["Gene"], ix["NrSamples"]
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= i_n:
            continue
        snp = fl[i_snp]
        if snp not in blood_rsids:
            continue
        gid = fl[i_g].split(".")[0]
        key = (gid, snp)
        if key not in need_pairs:
            continue
        try:
            z = float(fl[i_z])
        except Exception:
            continue
        if not np.isfinite(z) or abs(z) > Z_MAX:
            n_zfilter += 1
            continue
        if key not in blood or abs(z) > abs(blood[key]["z"]):
            blood[key] = dict(z=z, a1=fl[i_a1].upper(), a2=fl[i_a2].upper(),
                              n=int(fl[i_n]))
print(f"[eQTLGen] matched (gene,snp)={len(blood):,}  Zfilt={n_zfilter}", flush=True)

egfr = {}
with gzip.open(EGFR, "rt", encoding="utf-8", errors="replace") as f:
    h = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(h)}
    i_rs, i_a1, i_a2 = ix["RSID"], ix["Allele1"], ix["Allele2"]
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= i_a2:
            continue
        r = fl[i_rs]
        if r in blood_rsids:
            egfr[r] = (fl[i_a1].upper(), fl[i_a2].upper())
print(f"[eGFR] matched rsid={len(egfr):,}", flush=True)

def newbox():
    return dict(n=0, conc=0, disc=0, npal=0, pal=0, conc_npal=0, conc_pal=0)

def add(box, concordant, palindromic):
    box["n"] += 1
    if concordant:
        box["conc"] += 1
    else:
        box["disc"] += 1
    if palindromic:
        box["pal"] += 1
        if concordant:
            box["conc_pal"] += 1
    else:
        box["npal"] += 1
        if concordant:
            box["conc_npal"] += 1

def rate(a, b):
    return 100.0 * a / b if b else float("nan")

def emit(rows, block, organ, box, extra):
    rows.append(dict(block=block, organ=organ,
                     n=box["n"], n_nonpal=box["npal"], n_pal=box["pal"],
                     concordant=box["conc"], discordant=box["disc"],
                     concordance_pct=rate(box["conc"], box["n"]),
                     discordance_pct=rate(box["disc"], box["n"]),
                     concordance_nonpal_pct=rate(box["conc_npal"], box["npal"]),
                     concordance_pal_pct=rate(box["conc_pal"], box["pal"]),
                     notes=extra))

rows = []
a3_all, a3_pool = newbox(), newbox()
for ensg, v in blood_leads.items():
    b = blood.get((ensg, v["rsid"]))
    if b is None:
        continue
    f = harmonize(v["alt"], v["ref"], b["a1"])
    if f is None:
        continue
    beta_h = v["beta"] * f
    conc = (beta_h > 0) == (b["z"] > 0)
    pal = is_palindromic(v["ref"], v["alt"])
    add(a3_all, conc, pal)
emit(rows, "A3_eQTLGen_vs_GTExblood", "blood(all genes)", a3_all,
     "sign(GTEx blood beta harmonized to eQTLGen AssessedAllele) vs sign(eQTLGen Z)")

box_gtexonly = {}
for org in ORGANS:
    box = newbox()
    for ensg, ov in organ_leads[org].items():
        bv = blood_leads.get(ensg)
        if bv is None or bv["rsid"] != ov["rsid"]:
            continue
        f = harmonize(bv["alt"], bv["ref"], ov["alt"])
        if f is None:
            continue
        b_h = bv["beta"] * f
        add(box, (b_h > 0) == (ov["beta"] > 0), is_palindromic(bv["ref"], bv["alt"]))
    box_gtexonly[org] = box
    print(f"[A4-GTExonly {org}] shared-GTEx leads n={box['n']}  disc={box['disc']}", flush=True)

for org in ORGANS:
    mr = os.path.join(OUTDIR, f"step3_{org}_mr.tsv")
    box_eg, box_lit, box_ratio = newbox(), newbox(), newbox()
    n_shared = 0
    with open(mr, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["sign_disc"]:
                continue
            ensg = fl[ix["ensg"]]
            rsid = fl[ix["rsid"]]
            bl = blood_leads.get(ensg)
            if bl is None or bl["rsid"] != rsid:
                continue
            n_shared += 1
            pal = is_palindromic(bl["ref"], bl["alt"])
            try:
                b_tissue = float(fl[ix["b_tissue"]])
                sign_disc = fl[ix["sign_disc"]].strip().lower() in ("true", "1")
            except Exception:
                continue
            add(box_eg, not sign_disc, pal)
            ea = egfr.get(rsid)
            if ea is not None:
                f_lit = harmonize(bl["alt"], bl["ref"], ea[0])
                if f_lit is not None:
                    b_h = bl["beta"] * f_lit
                    add(box_lit, (b_h > 0) == (b_tissue > 0), pal)
            ol = organ_leads[org].get(ensg)
            if ol is not None and ol["rsid"] == rsid:
                f_r = harmonize(bl["alt"], bl["ref"], ol["alt"])
                if f_r is not None:
                    b_h = bl["beta"] * f_r
                    add(box_ratio, (b_h > 0) == (ol["beta"] > 0), pal)
    print(f"[A4 {org}] shared-lead rows={n_shared}", flush=True)
    emit(rows, "A4_eQTLGen_arm", org, box_eg, "shared lead; = sign_disc (blood eQTLGen vs tissue)")
    emit(rows, "A4_GTExblood_arm_lit", org, box_lit,
         "shared lead; GTEx blood beta harm. to eGFR Allele1 vs b_tissue (task-literal)")
    emit(rows, "A4_GTExblood_arm_ratio", org, box_ratio,
         "shared lead; GTEx blood beta harm. to organ lead alt vs organ lead beta (ratio-consistent)")
    emit(rows, "A4_GTExblood_arm_gtexonly", org, box_gtexonly[org],
         "GTEx-only shared lead (blood lead==organ lead); blood beta harm. to organ alt vs organ beta")

cols = ["block", "organ", "n", "n_nonpal", "n_pal", "concordant", "discordant",
        "concordance_pct", "discordance_pct", "concordance_nonpal_pct",
        "concordance_pal_pct", "notes"]
po = os.path.join(OUTDIR, "crosscohort_blood_swap.tsv")
with open(po, "w", encoding="utf-8") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        out = []
        for c in cols:
            v = r.get(c, "")
            if isinstance(v, float):
                out.append("" if np.isnan(v) else f"{v:.4f}")
            else:
                out.append(str(v))
        fo.write("\t".join(out) + "\n")

print("\n===== crosscohort_blood_swap =====")
for r in rows:
    print(f"  {r['block']:<26}{r['organ']:<16}n={r['n']:<5} "
          f"disc={r['discordance_pct']:.2f}%  conc={r['concordance_pct']:.2f}%  "
          f"(nonpal {r['concordance_nonpal_pct']:.2f}% / pal {r['concordance_pal_pct']:.2f}%)")
print(f"[saved] {po}")

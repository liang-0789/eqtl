# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import glob

import pandas as pd

REF = os.environ.get("FIBROQTL_REF", _paths.REF)
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

HYPR_DIR = os.path.join(REF, "susie", "out_hypr")
SUSIE_DIR = os.path.join(REF, "susie", "out_rescue")

def rd(pat, cols):
    fs = sorted(glob.glob(os.path.join(pat)))
    assert fs, f"no files: {pat}"
    return pd.concat([pd.read_csv(f, sep="\t", usecols=lambda c: c in cols, dtype=str)
                      for f in fs], ignore_index=True)

hypr = rd(os.path.join(HYPR_DIR, "shard_*.tsv"),
          {"locus_id", "layer", "pair", "gene", "ld_bin", "pp_orig", "n_snp_used",
           "hypr_pp", "hypr_regional", "hypr_cand_snp", "hypr_exp_by_snp",
           "hypr_call", "note"})
hypr = hypr.drop_duplicates("locus_id")
for c in ["hypr_pp", "hypr_regional", "hypr_exp_by_snp", "n_snp_used"]:
    hypr[c] = pd.to_numeric(hypr[c], errors="coerce")

sus = rd(os.path.join(SUSIE_DIR, "shard_*.tsv"),
         {"locus_id", "susie_main", "susie_max_H3", "susie_max_H4",
          "n_cs_pairs", "ld_rank", "note"})
sus = sus.drop_duplicates("locus_id").rename(
    columns={"note": "susie_note", "n_cs_pairs": "susie_n_cs_pairs"})

loci = pd.read_csv(os.path.join(REF, "susie", "loci.tsv"), sep="\t", dtype=str)
loci = loci[["locus_id", "layer", "pair", "gene", "ld_bin", "coloc_pp"]]
loci = loci.rename(columns={"coloc_pp": "abf_call"})

df = loci.merge(hypr, on="locus_id", how="left", suffixes=("", "_hypr"))
df = df.merge(sus, on="locus_id", how="left")

df["grp"] = "other"
df.loc[(df.abf_call == "H3") & (df.ld_bin == "<0.1"), "grp"] = "target(H3@r2<0.1)"
df.loc[(df.abf_call == "H4") & (df.ld_bin == ">=0.5"), "grp"] = "control(H4@r2>=0.5)"

df["hypr_ok"] = df.hypr_call.isin(["shared", "not_shared"])
df["susie_call"] = df.susie_main.fillna("NA")

po_loci = os.path.join(RES, "hypr_coloc_loci.tsv")
df.to_csv(po_loci, sep="\t", index=False)

rows = []

def add(group, key, sub):
    n = len(sub)
    ok = int(sub.hypr_ok.sum())
    sh = int((sub.hypr_call == "shared").sum())
    ns = int((sub.hypr_call == "not_shared").sum())
    rows.append({
        "group": group, "key": key, "n": n, "n_ok": ok,
        "hypr_shared": sh, "hypr_not_shared": ns,
        "pct_shared": round(sh / ok, 4) if ok else None,
        "median_pp": round(sub.hypr_pp.median(), 4) if ok else None,
        "n_fail": n - ok,
    })

add("ALL", "ALL", df)
for lay, sub in df.groupby("layer"):
    add("layer", lay, sub)
for lb, sub in df.groupby("ld_bin"):
    add("ld_bin", lb, sub)
for g, sub in df.groupby("grp"):
    add("grp", g, sub)
for g in ["target(H3@r2<0.1)", "control(H4@r2>=0.5)"]:
    sub = df[df.grp == g]
    for lay, s2 in sub.groupby("layer"):
        add(f"{g} x layer", lay, s2)
for lay, sub in df.groupby("layer"):
    for cd, s2 in sub.groupby("susie_call"):
        if len(s2) >= 10:
            add(f"layer x susie {lay}", cd, s2)
for g in ["target(H3@r2<0.1)", "control(H4@r2>=0.5)"]:
    sub = df[df.grp == g]
    for cd, s2 in sub.groupby("susie_call"):
        add(f"grp x susie {g}", cd, s2)
for g in ["target(H3@r2<0.1)", "control(H4@r2>=0.5)"]:
    sub = df[(df.grp == g) & (df.hypr_regional >= 0.9)]
    add(f"grp x regional>=0.9 {g}", "ALL", sub)
    for lay, s2 in sub.groupby("layer"):
        add(f"grp x regional>=0.9 {g}", lay, s2)
for lay, sub in df.groupby("layer"):
    for cd, s2 in sub.groupby("abf_call"):
        if len(s2) >= 10:
            add(f"layer x abf {lay}", cd, s2)

out = pd.DataFrame(rows)
po_sum = os.path.join(RES, "hypr_coloc_summary.tsv")
out.to_csv(po_sum, sep="\t", index=False)

pd.set_option("display.width", 200)
pd.set_option("display.max_rows", 200)
print(out.to_string(index=False))
print()
print(f"[loci] {po_loci}")
print(f"[summary] {po_sum}")
print(f"[fail] {int((~df.hypr_ok).sum())} / {len(df)}")
if (~df.hypr_ok).any():
    print(df.loc[~df.hypr_ok, ["locus_id", "note"]].head(20).to_string(index=False))

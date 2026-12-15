# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import math

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
Z_GWAS = 5.45
Z_STRONG = 10.0

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def fv(r, k):
    try:
        v = float(r[k])
        return v if math.isfinite(v) else None
    except Exception:
        return None

def bin_of(r2):
    if r2 is None:
        return None
    if r2 >= 0.5:
        return "LD_PROXY"
    if r2 >= 0.1:
        return "PARTIAL"
    return "INDEPENDENT"

def load_blood_leads():
    return {r["gene_id"]: r["rsid"].strip()
            for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv"))}

def load_ensembl_pairs():
    
    out = {}
    p = os.path.join(RES, "ensembl_ld_pairs.tsv")
    if os.path.exists(p):
        for r in rd(p):
            if not r["layer"].startswith("blood-tissue"):
                continue
            pair = r["pair"]
            if "_vs_" not in pair:
                continue
            a, b = pair.split("_vs_")
            if a != "blood":
                continue
            if r.get("status_ensembl", "").strip() != "OK":
                continue
            r2 = fv(r, "r2_ensembl")
            if r2 is not None:
                out[(b, r["gene"])] = r2
    p2 = os.path.join(RES, "ensembl_ld_gene_pairs.tsv")
    if os.path.exists(p2):
        for r in rd(p2):
            if r.get("status_ensembl", "").strip() != "OK":
                continue
            r2 = fv(r, "r2_ensembl")
            if r2 is not None:
                out[(r["organ"], r["gene"])] = r2
    return out

def load_lead_pairs():
    
    out = {}
    for r in rd(os.path.join(RES, "lead_ld_pairs.tsv")):
        if not r["layer"].startswith("blood-tissue"):
            continue
        pair = r["pair"]
        if "_vs_" not in pair:
            continue
        a, b = pair.split("_vs_")
        if a != "blood":
            continue
        organ = b
        g = r["gene"]
        status = r["status"].strip()
        r2 = fv(r, "r2")
        k = (organ, g)
        prev = out.get(k)
        if prev is not None and prev[0] == "OK" and status != "OK":
            continue
        out[k] = (status, r2, "panel" if status == "OK" else "")
    for k, r2 in load_ensembl_pairs().items():
        prev = out.get(k)
        if prev is None or prev[0] != "OK":
            out[k] = ("OK", r2, "ensembl")
    return out

def classify(organ, ensg, tissue_lead, blood_lead, pairs):
    if not blood_lead:
        return "NO_BLOOD", None, "", "", ""
    if blood_lead == tissue_lead:
        return "SAME", 1.0, blood_lead, tissue_lead, "identical"
    rec = pairs.get((organ, ensg))
    if rec is None:
        return "NO_PAIR", None, blood_lead, tissue_lead, ""
    status, r2, src = rec
    if status != "OK" or r2 is None:
        return "NO_PANEL", None, blood_lead, tissue_lead, ""
    return bin_of(r2), r2, blood_lead, tissue_lead, src

def main():
    blood = load_blood_leads()
    pairs = load_lead_pairs()

    rows = []
    for o in ORGANS:
        mr = rd(os.path.join(RES, "step3_%s_mr.tsv" % o))
        for r in mr:
            z_dis = fv(r, "z_egfr")
            if z_dis is None or abs(z_dis) < Z_GWAS:
                continue
            ensg = r["ensg"]
            tissue_lead = r["rsid"].strip()
            blood_lead = blood.get(ensg, "")
            cls, r2, bl, tl, src = classify(o, ensg, tissue_lead, blood_lead, pairs)
            zb = fv(r, "z_blood")
            zt = fv(r, "z_tissue")
            strong = (zb is not None and zt is not None
                      and abs(zb) >= Z_STRONG and abs(zt) >= Z_STRONG)
            rows.append(dict(
                organ=o, gene=r["gene"], ensg=ensg, disease_z="%.4f" % z_dis,
                tissue_lead=tl, blood_lead=bl,
                cls=cls, r2="" if r2 is None else "%.4f" % r2, ld_source=src,
                strong_f4="True" if strong else "False",
                z_blood="" if zb is None else "%.3f" % zb,
                z_tissue="" if zt is None else "%.3f" % zt,
                sign_disc=r.get("sign_disc", ""),
            ))

    po = os.path.join(RES, "disease_target_ld_revaluation.tsv")
    cols = ["organ", "gene", "ensg", "disease_z", "tissue_lead", "blood_lead",
            "cls", "r2", "ld_source", "strong_f4", "z_blood", "z_tissue", "sign_disc"]
    with open(po, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("[saved] %s  (n=%d)" % (po, len(rows)))

    classes = ["SAME", "LD_PROXY", "PARTIAL", "INDEPENDENT",
               "NO_PANEL", "NO_PAIR", "NO_BLOOD"]

    summary = []
    for subset, tag in ((rows, "all"), ([r for r in rows if r["strong_f4"] == "True"], "F4_strong")):
        for o in ORGANS:
            sub = [r for r in subset if r["organ"] == o]
            n = len(sub)
            if not n:
                continue
            cnt = {c: sum(1 for r in sub if r["cls"] == c) for c in classes}
            determ = n - cnt["NO_BLOOD"]
            adjud = cnt["SAME"] + cnt["LD_PROXY"] + cnt["PARTIAL"] + cnt["INDEPENDENT"]
            transfer = cnt["SAME"] + cnt["LD_PROXY"]
            diff = cnt["LD_PROXY"] + cnt["PARTIAL"] + cnt["INDEPENDENT"] + cnt["NO_PANEL"] + cnt["NO_PAIR"]
            summary.append(dict(
                subset=tag, organ=o, n_disease_genes=n,
                n_no_blood=cnt["NO_BLOOD"], n_determinable=determ,
                n_same=cnt["SAME"], n_diff_lead=diff,
                n_ld_proxy=cnt["LD_PROXY"], n_partial=cnt["PARTIAL"],
                n_independent=cnt["INDEPENDENT"],
                n_no_panel=cnt["NO_PANEL"] + cnt["NO_PAIR"], n_adjudicated=adjud,
                pct_same="" if not determ else "%.2f" % (100.0 * cnt["SAME"] / determ),
                pct_transferable="" if not determ else "%.2f" % (100.0 * transfer / determ),
                pct_transferable_adjudicated="" if not adjud else "%.2f" % (100.0 * transfer / adjud),
                pct_independent="" if not adjud else "%.2f" % (100.0 * cnt["INDEPENDENT"] / adjud),
            ))
            print("%-8s %-10s n=%3d  determ=%3d  same=%3d  difflead=%3d  "
                  "(proxy=%d partial=%d indep=%d nopanel=%d)  transfer=%.1f%%  indep=%.1f%%"
                  % (tag, o, n, determ, cnt["SAME"], diff,
                     cnt["LD_PROXY"], cnt["PARTIAL"], cnt["INDEPENDENT"],
                     cnt["NO_PANEL"] + cnt["NO_PAIR"],
                     100.0 * transfer / determ if determ else float("nan"),
                     100.0 * cnt["INDEPENDENT"] / adjud if adjud else float("nan")))

    ps = os.path.join(RES, "disease_target_ld_summary.tsv")
    scols = ["subset", "organ", "n_disease_genes", "n_no_blood", "n_determinable",
             "n_same", "n_diff_lead", "n_ld_proxy", "n_partial", "n_independent",
             "n_no_panel", "n_adjudicated", "pct_same", "pct_transferable",
             "pct_transferable_adjudicated", "pct_independent"]
    with open(ps, "w", encoding="utf-8") as f:
        f.write("\t".join(scols) + "\n")
        for r in summary:
            f.write("\t".join(str(r[c]) for c in scols) + "\n")
    print("[saved] %s" % ps)

if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import gzip
import math

from step37_disease_target_ld import (          # noqa: E402
    RES, Z_GWAS, Z_STRONG, rd, fv,
    load_blood_leads, load_lead_pairs, classify,
)

sys.stdout.reconfigure(encoding="utf-8")

FN = os.path.join(_paths.DATA, "finngen")
R10 = os.path.join(_paths.DKD, "finngen_r10")
CONFIG = [
    ("AF",      os.path.join(FN, "finngen_R12_I9_AF.gz"),                   "心房颤动(R12)"),
    ("CKD",     os.path.join(R10, "finngen_R10_N14_CHRONKIDNEYDIS.gz"),     "慢性肾病(R10)"),
    ("RENFAIL", os.path.join(R10, "finngen_R10_N14_RENFAIL.gz"),            "肾衰竭(R10)"),
]
ORGANS = ["kidney", "colon", "esophagus", "atrium"]

def needed_rsids(organ):
    
    s = set()
    for r in rd(os.path.join(RES, "step3_%s_mr.tsv" % organ)):
        v = r["rsid"].strip()
        if v:
            s.add(v)
    return s

def scan_gwas(path, wanted):
    
    out = {}
    n_line = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").lstrip("#").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for need in ("rsids", "beta", "sebeta", "pval"):
            if need not in ix:
                raise SystemExit("FinnGen 文件缺少列 %s，实际表头: %s" % (need, hdr))
        for line in f:
            n_line += 1
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["sebeta"]:
                continue
            rs = fl[ix["rsids"]]
            if not rs or rs == "NA":
                continue
            hit = None
            for x in rs.split(","):
                if x in wanted:
                    hit = x
                    break
            if hit is None:
                continue
            try:
                b = float(fl[ix["beta"]])
                se = float(fl[ix["sebeta"]])
            except Exception:
                continue
            if se <= 0 or not math.isfinite(b):
                continue
            z = b / se
            p = None
            try:
                p = float(fl[ix["pval"]])
            except Exception:
                pass
            prev = out.get(hit)
            if prev is None or abs(z) > abs(prev[0]):
                out[hit] = (z, b, se, p)
    print("  scanned %d variants -> matched %d rsids" % (n_line, len(out)))
    return out

def run_one(label, path, trait, blood, pairs):
    
    if not os.path.exists(path):
        print("[skip] 缺少文件 %s" % path)
        return []
    want = set()
    for o in ORGANS:
        want |= needed_rsids(o)
    print("[%s] %s  目标 rsid(四器官并集)=%d" % (label, trait, len(want)))
    gwas = scan_gwas(path, want)

    rows = []
    for organ in ORGANS:
        for r in rd(os.path.join(RES, "step3_%s_mr.tsv" % organ)):
            ensg = r["ensg"]
            lead = r["rsid"].strip()
            rec = gwas.get(lead)
            if rec is None:
                continue
            z_dis = rec[0]
            if abs(z_dis) < Z_GWAS:
                continue
            cls, r2, bl, tl, src = classify(organ, ensg, lead, blood.get(ensg, ""), pairs)
            zb, zt = fv(r, "z_blood"), fv(r, "z_tissue")
            strong = (zb is not None and zt is not None
                      and abs(zb) >= Z_STRONG and abs(zt) >= Z_STRONG)
            rows.append(dict(disease=label, trait=trait, organ=organ,
                             gene=r["gene"], ensg=ensg,
                             disease_z="%.4f" % z_dis,
                             gwas_p="" if rec[3] is None else "%.3g" % rec[3],
                             tissue_lead=tl, blood_lead=bl,
                             cls=cls, r2="" if r2 is None else "%.4f" % r2,
                             ld_source=src,
                             strong_f4="True" if strong else "False",
                             z_blood="" if zb is None else "%.3f" % zb,
                             z_tissue="" if zt is None else "%.3f" % zt))
    po = os.path.join(RES, "disease_target_ld_%s.tsv" % label)
    cols = ["disease", "trait", "organ", "gene", "ensg", "disease_z", "gwas_p",
            "tissue_lead", "blood_lead", "cls", "r2", "ld_source", "strong_f4",
            "z_blood", "z_tissue"]
    with open(po, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for x in rows:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    print("[%s] 疾病关联基因 %d -> %s" % (label, len(rows), po))
    return rows

def summarize(all_rows, tag):
    
    classes = ["SAME", "LD_PROXY", "PARTIAL", "INDEPENDENT",
               "NO_PANEL", "NO_PAIR", "NO_BLOOD"]
    cells = sorted({(r["disease"], r["organ"]) for r in all_rows})
    cells += [("ALL", o) for o in ORGANS]
    cells += [(d, "ALL") for d in sorted({r["disease"] for r in all_rows})]
    out = []
    for d, o in cells:
        sub = [r for r in all_rows
               if (d == "ALL" or r["disease"] == d) and (o == "ALL" or r["organ"] == o)]
        n = len(sub)
        if not n:
            continue
        cnt = {c: sum(1 for r in sub if r["cls"] == c) for c in classes}
        determ = n - cnt["NO_BLOOD"]
        adjud = cnt["SAME"] + cnt["LD_PROXY"] + cnt["PARTIAL"] + cnt["INDEPENDENT"]
        transfer = cnt["SAME"] + cnt["LD_PROXY"]
        out.append(dict(
            subset=tag, disease=d, organ=o, n_disease_genes=n,
            n_no_blood=cnt["NO_BLOOD"], n_determinable=determ,
            n_same=cnt["SAME"], n_diff_lead=determ - cnt["SAME"],
            n_ld_proxy=cnt["LD_PROXY"], n_partial=cnt["PARTIAL"],
            n_independent=cnt["INDEPENDENT"],
            n_no_panel=cnt["NO_PANEL"] + cnt["NO_PAIR"], n_adjudicated=adjud,
            pct_same="" if not determ else "%.2f" % (100.0 * cnt["SAME"] / determ),
            pct_transferable_adjudicated="" if not adjud else "%.2f" % (100.0 * transfer / adjud),
            pct_independent="" if not adjud else "%.2f" % (100.0 * cnt["INDEPENDENT"] / adjud),
        ))
        print("%-9s %-8s %-10s n=%3d determ=%3d adjud=%2d  same=%2d proxy=%2d "
              "partial=%d indep=%d nopanel=%2d  transfer=%5.1f%%  indep=%5.1f%%"
              % (tag, d, o, n, determ, adjud, cnt["SAME"], cnt["LD_PROXY"],
                 cnt["PARTIAL"], cnt["INDEPENDENT"], cnt["NO_PANEL"] + cnt["NO_PAIR"],
                 100.0 * transfer / adjud if adjud else float("nan"),
                 100.0 * cnt["INDEPENDENT"] / adjud if adjud else float("nan")))
    return out

def main():
    blood = load_blood_leads()
    pairs = load_lead_pairs()
    all_rows = []
    for label, path, trait in CONFIG:
        all_rows += run_one(label, path, trait, blood, pairs)

    po = os.path.join(RES, "disease_target_ld_multi.tsv")
    cols = ["disease", "trait", "organ", "gene", "ensg", "disease_z", "gwas_p",
            "tissue_lead", "blood_lead", "cls", "r2", "ld_source", "strong_f4",
            "z_blood", "z_tissue"]
    with open(po, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for x in all_rows:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    print("[saved] %s (n=%d)" % (po, len(all_rows)))

    ps = os.path.join(RES, "disease_target_ld_multi_summary.tsv")
    rows = []
    rows += summarize(all_rows, "all")
    strong = [r for r in all_rows if r["strong_f4"] == "True"]
    if strong:
        rows += summarize(strong, "F4_strong")
    scols = ["subset", "disease", "organ", "n_disease_genes", "n_no_blood",
             "n_determinable", "n_same", "n_diff_lead", "n_ld_proxy",
             "n_partial", "n_independent", "n_no_panel", "n_adjudicated",
             "pct_same", "pct_transferable_adjudicated", "pct_independent"]
    with open(ps, "w", encoding="utf-8") as f:
        f.write("\t".join(scols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in scols) + "\n")
    print("[saved] %s" % ps)

if __name__ == "__main__":
    main()

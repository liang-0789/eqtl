# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import json
import time
import urllib.error
import urllib.parse
import urllib.request

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
SRC = os.path.join(RES, "disease_target_ld_AF.tsv")
FILL = os.path.join(RES, "ensembl_ld_pairs.tsv")
OUT = os.path.join(RES, "disease_target_ld_AF_filled.tsv")
OUT_SUM = os.path.join(RES, "disease_target_ld_AF_filled_summary.tsv")

BASE = "https://rest.ensembl.org/ld/human/pairwise/%s/%s?population_name=1000GENOMES:phase_3:EUR"
SLEEP = 0.12
RETRY = 3

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def query(rs1, rs2):
    url = BASE % (urllib.parse.quote(rs1), urllib.parse.quote(rs2))
    last = ""
    for k in range(RETRY):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=30) as f:
                data = json.load(f)
            if not data:
                return "NOT_FOUND", None
            return "OK", float(data[0]["r2"])
        except urllib.error.HTTPError as e:
            if e.code == 400:
                return "NOT_FOUND", None
            last = "HTTP%d" % e.code
            time.sleep(1.0 * (k + 1))
        except Exception as e:
            last = type(e).__name__
            time.sleep(1.0 * (k + 1))
    return "ERROR:" + last, None

def bin_of(r2):
    if r2 is None:
        return None
    if r2 >= 0.5:
        return "LD_PROXY"
    if r2 >= 0.1:
        return "PARTIAL"
    return "INDEPENDENT"

def load_fill():
    out = {}
    if not os.path.exists(FILL):
        return out
    for r in rd(FILL):
        if not r["layer"].startswith("blood-tissue"):
            continue
        if r["status_ensembl"] != "OK" or not r["r2_ensembl"]:
            continue
        pair = r["pair"]
        if "_vs_" not in pair:
            continue
        a, b = pair.split("_vs_")
        if a != "blood":
            continue
        out[(b, r["gene"])] = float(r["r2_ensembl"])
    return out

def main():
    rows = rd(SRC)
    fill = load_fill()
    print("[load] AF 演示层 %d 个基因；Ensembl 已有 %d 条 blood-tissue 记录"
          % (len(rows), len(fill)))

    cols = ["disease", "organ", "gene", "ensg", "disease_z", "gwas_p",
            "tissue_lead", "blood_lead", "cls_before", "r2_before",
            "r2_ensembl", "src", "status_ensembl", "cls_after", "r2_after",
            "strong_f4", "z_blood", "z_tissue"]
    out = []
    n_rescued = 0
    for r in rows:
        organ, gene = r["organ"], r["gene"]
        tl, bl = r["tissue_lead"].strip(), r["blood_lead"].strip()
        cls = r["cls"]
        r2e, src, st = "", "", ""

        if cls in ("NO_PANEL", "NO_PAIR") and tl and bl and tl != bl:
            v = fill.get((organ, gene))
            if v is not None:
                r2e, src, st = v, "fill_file", "OK"
            else:
                st, v = query(tl, bl)
                time.sleep(SLEEP)
                if v is not None:
                    r2e, src = v, "live"
            if st == "OK":
                n_rescued += 1
            print("  %-12s %-10s %-12s %-11s -> %s r2=%s"
                  % (organ, gene, tl, bl, st,
                     "" if r2e == "" else "%.4f" % r2e), flush=True)

        if r2e != "":
            cls_after = bin_of(r2e)
            r2_after = "%.4f" % r2e
            r2e_s = "%.4f" % r2e
        elif cls in ("NO_PANEL", "NO_PAIR"):
            cls_after = "NO_PANEL"
            r2_after = ""
            r2e_s = ""
        else:
            cls_after = cls
            r2_after = r["r2"]
            r2e_s = ""

        out.append(dict(disease=r["disease"], organ=organ, gene=gene, ensg=r["ensg"],
                        disease_z=r["disease_z"], gwas_p=r["gwas_p"],
                        tissue_lead=tl, blood_lead=bl,
                        cls_before=cls, r2_before=r["r2"],
                        r2_ensembl=r2e_s, src=src, status_ensembl=st,
                        cls_after=cls_after, r2_after=r2_after,
                        strong_f4=r["strong_f4"],
                        z_blood=r["z_blood"], z_tissue=r["z_tissue"]))

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for x in out:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    print("[saved] %s" % OUT)

    classes = ["SAME", "LD_PROXY", "PARTIAL", "INDEPENDENT",
               "NO_PANEL", "NO_PAIR", "NO_BLOOD"]
    summ = []
    for tag, key in (("before", "cls_before"), ("after", "cls_after")):
        cnt = {c: sum(1 for x in out if x[key] == c) for c in classes}
        n = len(out)
        determ = n - cnt["NO_BLOOD"]
        adjud = cnt["SAME"] + cnt["LD_PROXY"] + cnt["PARTIAL"] + cnt["INDEPENDENT"]
        transfer = cnt["SAME"] + cnt["LD_PROXY"]
        summ.append(dict(tag=tag, n=n, n_no_blood=cnt["NO_BLOOD"],
                         n_determinable=determ, n_same=cnt["SAME"],
                         n_ld_proxy=cnt["LD_PROXY"], n_partial=cnt["PARTIAL"],
                         n_independent=cnt["INDEPENDENT"],
                         n_unresolved=cnt["NO_PANEL"] + cnt["NO_PAIR"],
                         n_adjudicated=adjud,
                         pct_transferable="" if not adjud else "%.2f" % (100.0 * transfer / adjud),
                         pct_independent="" if not adjud else "%.2f" % (100.0 * cnt["INDEPENDENT"] / adjud)))
    scols = ["tag", "n", "n_no_blood", "n_determinable", "n_same", "n_ld_proxy",
             "n_partial", "n_independent", "n_unresolved", "n_adjudicated",
             "pct_transferable", "pct_independent"]
    with open(OUT_SUM, "w", encoding="utf-8") as f:
        f.write("\t".join(scols) + "\n")
        for x in summ:
            f.write("\t".join(str(x[c]) for c in scols) + "\n")
    for x in summ:
        print("[%s] adjudicated=%d  transfer=%s%%  independent=%s%%  unresolved=%d"
              % (x["tag"], x["n_adjudicated"], x["pct_transferable"],
                 x["pct_independent"], x["n_unresolved"]))
    print("[saved] %s  (rescued=%d)" % (OUT_SUM, n_rescued))

if __name__ == "__main__":
    main()

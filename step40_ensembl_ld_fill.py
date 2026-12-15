# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import argparse
import csv
import json
import random
import time
import urllib.error
import urllib.parse
import urllib.request

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES

BASE = "https://rest.ensembl.org/ld/human/pairwise/%s/%s?population_name=1000GENOMES:phase_3:EUR"
PAIRS = os.path.join(RES, "lead_ld_pairs.tsv")
OUT_FILL = os.path.join(RES, "ensembl_ld_pairs.tsv")
OUT_VAL = os.path.join(RES, "ensembl_ld_validation.tsv")
OUT_VAL_JSON = os.path.join(RES, "ensembl_ld_validation.json")

SLEEP = 0.10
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
                return "NOT_FOUND", "", ""
            d = data[0]
            return "OK", d.get("r2", ""), d.get("d_prime", "")
        except urllib.error.HTTPError as e:
            if e.code == 400:
                return "NOT_FOUND", "", ""
            if e.code == 429:
                time.sleep(2.0 * (k + 1))
                last = "429"
                continue
            last = "HTTP%d" % e.code
            time.sleep(0.8 * (k + 1))
        except Exception as e:
            last = type(e).__name__
            time.sleep(0.8 * (k + 1))
    return "ERROR:" + last, "", ""

def stage_validate(n=200, seed=20261024):
    rows = [r for r in rd(PAIRS) if r["status"] == "OK" and r.get("r2")]
    random.seed(seed)
    samp = random.sample(rows, min(n, len(rows)))
    print("[validate] 本地已算对 %d，抽样 %d 重查 Ensembl" % (len(rows), len(samp)))
    recs = []
    for i, r in enumerate(samp, 1):
        st, r2, dp = query(r["rsid_a"], r["rsid_b"])
        recs.append(dict(layer=r["layer"], gene=r["gene"],
                         rsid_a=r["rsid_a"], rsid_b=r["rsid_b"],
                         r2_local=r["r2"], r2_ensembl=r2, dprime=dp, status=st))
        if i % 25 == 0:
            print("  %d/%d" % (i, len(samp)))
        time.sleep(SLEEP)

    with open(OUT_VAL, "w", encoding="utf-8") as f:
        cols = ["layer", "gene", "rsid_a", "rsid_b", "r2_local", "r2_ensembl", "dprime", "status"]
        f.write("\t".join(cols) + "\n")
        for x in recs:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")

    ok = [x for x in recs if x["status"] == "OK"]
    out = dict(n_sampled=len(recs), n_ok=len(ok),
               n_not_found=sum(1 for x in recs if x["status"] == "NOT_FOUND"),
               n_error=sum(1 for x in recs if x["status"].startswith("ERROR")))
    if ok:
        import numpy as np
        a = np.array([float(x["r2_local"]) for x in ok])
        b = np.array([float(x["r2_ensembl"]) for x in ok])
        diff = np.abs(a - b)
        binof = lambda v: 0 if v < 0.1 else (1 if v < 0.5 else 2)
        agree = sum(1 for x, y in zip(a, b) if binof(x) == binof(y))
        out.update(
            pearson=round(float(np.corrcoef(a, b)[0, 1]), 4),
            spearman=round(float(__import__("scipy.stats", fromlist=["x"]).spearmanr(a, b)[0]), 4),
            median_abs_diff=round(float(np.median(diff)), 4),
            p90_abs_diff=round(float(np.percentile(diff, 90)), 4),
            max_abs_diff=round(float(diff.max()), 4),
            bin_agreement=round(agree / len(ok), 4),
            n_bin=len(ok),
        )
    with open(OUT_VAL_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("[validate] %s" % json.dumps(out, ensure_ascii=False))
    print("[saved] %s" % OUT_VAL)

def stage_fill(workers=8):
    rows = [r for r in rd(PAIRS) if r["status"] != "OK"]
    done = set()
    if os.path.exists(OUT_FILL):
        for r in rd(OUT_FILL):
            if r["status_ensembl"] in ("OK", "NOT_FOUND"):
                done.add((r["rsid_a"], r["rsid_b"]))
        print("[fill] 已有 %d 对，续跑" % len(done))
    todo = [r for r in rows if (r["rsid_a"], r["rsid_b"]) not in done]
    print("[fill] 待查 %d / %d 对，并发 %d" % (len(todo), len(rows), workers))

    from concurrent.futures import ThreadPoolExecutor, as_completed
    import threading

    lock = threading.Lock()
    last = [0.0]

    def gate():
        
        with lock:
            now = time.time()
            wait = last[0] + SLEEP - now
            if wait > 0:
                time.sleep(wait)
                now = time.time()
            last[0] = now

    def task(r):
        gate()
        st, r2, dp = query(r["rsid_a"], r["rsid_b"])
        return r, st, r2, dp

    new = not os.path.exists(OUT_FILL)
    cols = ["layer", "pair", "gene", "rsid_a", "rsid_b",
            "r2_local", "r2_ensembl", "dprime_ensembl", "status_ensembl"]
    n_ok = n_nf = n_err = 0
    with open(OUT_FILL, "a", encoding="utf-8") as f, \
            ThreadPoolExecutor(max_workers=workers) as ex:
        if new:
            f.write("\t".join(cols) + "\n")
            f.flush()
        futs = [ex.submit(task, r) for r in todo]
        for i, fu in enumerate(as_completed(futs), 1):
            r, st, r2, dp = fu.result()
            f.write("\t".join([r["layer"], r["pair"], r["gene"], r["rsid_a"],
                               r["rsid_b"], r.get("r2", ""), r2, dp, st]) + "\n")
            if st == "OK":
                n_ok += 1
            elif st == "NOT_FOUND":
                n_nf += 1
            else:
                n_err += 1
            if i % 200 == 0:
                f.flush()
                print("  %d/%d  ok=%d notfound=%d err=%d" % (i, len(todo), n_ok, n_nf, n_err),
                      flush=True)
    print("[fill] 完成 ok=%d not_found=%d error=%d -> %s" % (n_ok, n_nf, n_err, OUT_FILL))

def stage_gap(workers=6):
    
    import glob
    dst = os.path.join(RES, "ensembl_ld_gene_pairs.tsv")
    uniq = {}
    for src in glob.glob(os.path.join(RES, "disease_target_ld_*.tsv")):
        if os.path.basename(src).startswith("disease_target_ld_multi"):
            continue
        for r in rd(src):
            if r.get("cls") != "NO_PAIR":
                continue
            bl = (r.get("blood_lead") or "").strip()
            tl = (r.get("tissue_lead") or "").strip()
            if bl and tl and bl != tl:
                uniq[(r["organ"], r["ensg"], bl, tl)] = r
    done = set()
    if os.path.exists(dst):
        for r in rd(dst):
            if r["status_ensembl"] in ("OK", "NOT_FOUND"):
                done.add((r["organ"], r["gene"], r["rsid_a"], r["rsid_b"]))
        print("[gap] 已有 %d 对，续跑" % len(done))
    todo = [v for k, v in uniq.items() if k not in done]
    print("[gap] 待查 %d / %d 对，并发 %d" % (len(todo), len(uniq), workers))

    from concurrent.futures import ThreadPoolExecutor, as_completed
    import threading

    lock = threading.Lock()
    last = [0.0]

    def gate():
        with lock:
            now = time.time()
            wait = last[0] + SLEEP - now
            if wait > 0:
                time.sleep(wait)
                now = time.time()
            last[0] = now

    def task(r):
        gate()
        st, r2, dp = query(r["blood_lead"], r["tissue_lead"])
        return r, st, r2, dp

    new = not os.path.exists(dst)
    cols = ["organ", "gene", "rsid_a", "rsid_b", "r2_ensembl", "dprime_ensembl", "status_ensembl"]
    n_ok = n_nf = n_err = 0
    with open(dst, "a", encoding="utf-8") as f, ThreadPoolExecutor(max_workers=workers) as ex:
        if new:
            f.write("\t".join(cols) + "\n")
            f.flush()
        futs = [ex.submit(task, r) for r in todo]
        for fu in as_completed(futs):
            r, st, r2, dp = fu.result()
            f.write("\t".join([r["organ"], r["ensg"], r["blood_lead"], r["tissue_lead"],
                               r2, dp, st]) + "\n")
            if st == "OK":
                n_ok += 1
            elif st == "NOT_FOUND":
                n_nf += 1
            else:
                n_err += 1
        f.flush()
    print("[gap] 完成 ok=%d not_found=%d error=%d -> %s" % (n_ok, n_nf, n_err, dst))

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["validate", "fill", "gap"], required=True)
    ap.add_argument("--n", type=int, default=200)
    a = ap.parse_args()
    if a.stage == "validate":
        stage_validate(a.n)
    elif a.stage == "fill":
        stage_fill()
    else:
        stage_gap()

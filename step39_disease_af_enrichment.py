# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import gzip
import json
import math
import random

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
AF = os.path.join(_paths.DATA, "finngen", "finngen_R12_I9_AF.gz")
THRESH = [1.96, 2.0, 3.0, 4.0, 5.45]
NB = 50
CAP = 20000
NREP = 2000
SEED = 20261024

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def scan(wanted):
    
    rng = random.Random(SEED)
    pool = [[] for _ in range(NB)]
    seen = [0] * NB
    hits = {}
    n_line = 0
    with gzip.open(AF, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").lstrip("#").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        ic = ix["rsids"]
        ib, ise, iaf = ix["beta"], ix["sebeta"], ix["af_alt"]
        ip = ix["pval"]
        for line in f:
            n_line += 1
            if n_line % 5000000 == 0:
                print("  ... 已扫描 %d 行" % n_line, flush=True)
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= iaf:
                continue
            try:
                b = float(fl[ib])
                se = float(fl[ise])
                af = float(fl[iaf])
            except Exception:
                continue
            if se <= 0 or not (0.0 <= af <= 1.0):
                continue
            z = b / se
            if not math.isfinite(z):
                continue
            az = abs(z)
            k = min(NB - 1, int(af * NB))
            seen[k] += 1
            s = pool[k]
            if len(s) < CAP:
                s.append(az)
            else:
                j = rng.randrange(seen[k])
                if j < CAP:
                    s[j] = az
            rs = fl[ic]
            if rs and rs != "NA" and wanted:
                if "," in rs:
                    for x in rs.split(","):
                        if x in wanted:
                            pv = None
                            try:
                                pv = float(fl[ip])
                            except Exception:
                                pass
                            prev = hits.get(x)
                            if prev is None or az > abs(prev[0]):
                                hits[x] = (z, af, pv)
                elif rs in wanted:
                    pv = None
                    try:
                        pv = float(fl[ip])
                    except Exception:
                        pass
                    prev = hits.get(rs)
                    if prev is None or az > abs(prev[0]):
                        hits[rs] = (z, af, pv)
    print("[scan] %d variants, 命中 %d / %d 个目标 rsid"
          % (n_line, len(hits), len(wanted)), flush=True)
    return hits, pool, seen

def perm_null(pool, buckets_per_gene):
    
    prob = {}
    for k, n in buckets_per_gene.items():
        s = pool[k]
        if not s or n == 0:
            continue
        prob[k] = [sum(1 for v in s if v >= t) / len(s) for t in THRESH]
    rng = random.Random(SEED + 1)
    null = {t: [] for t in THRESH}
    for _ in range(NREP):
        for j, t in enumerate(THRESH):
            c = 0
            for k, n in buckets_per_gene.items():
                p = prob.get(k)
                if not p or p[j] <= 0:
                    continue
                c += rng.binomialvariate(n, p[j])
            null[t].append(c)
    return null

def main():
    leads = rd(os.path.join(RES, "step3_atrium_mr.tsv"))
    wanted = {r["rsid"].strip() for r in leads if r["rsid"].strip()}
    print("[scan] 目标 rsid %d，开始扫描 %s" % (len(wanted), os.path.basename(AF)), flush=True)
    hits, pool, seen = scan(wanted)
    print("[scan] 分层背景：%d 层，样本量 %d–%d"
          % (len([s for s in pool if s]), min(len(s) for s in pool if s),
             max(len(s) for s in pool if s)))

    rows = []
    buckets = {}
    for r in leads:
        rs = r["rsid"].strip()
        h = hits.get(rs)
        if h is None:
            continue
        z, af, pv = h
        k = min(NB - 1, int(af * NB))
        buckets[k] = buckets.get(k, 0) + 1
        rows.append(dict(gene=r["gene"], ensg=r.get("ensg", ""), rsid=rs,
                         z_af="%.4f" % z,
                         p_af="" if pv is None else "%.3g" % pv,
                         af_alt="%.4f" % af, af_bucket=k,
                         z_blood=r.get("z_blood", ""), z_tissue=r.get("z_tissue", "")))
    po = os.path.join(RES, "disease_af_gene_z.tsv")
    cols = ["gene", "ensg", "rsid", "z_af", "p_af", "af_alt", "af_bucket", "z_blood", "z_tissue"]
    with open(po, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for x in rows:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    print("[saved] %s (%d 行)" % (po, len(rows)))

    n = len(rows)
    null = perm_null(pool, buckets)
    out = []
    for t in THRESH:
        obs = sum(1 for x in rows if abs(float(x["z_af"])) >= t)
        nl = sorted(null[t])
        mu = sum(nl) / len(nl)
        p = (1 + sum(1 for v in nl if v >= obs)) / (len(nl) + 1)
        out.append(dict(threshold=t, n_total=n, n_observed=obs,
                        pct_observed=round(100.0 * obs / n, 3),
                        null_mean=round(mu, 2),
                        null_p95=nl[int(0.95 * (len(nl) - 1))],
                        fold="" if mu == 0 else round(obs / mu, 2),
                        emp_p=p))
        print("  |z|>=%.2f  obs=%3d (%.2f%%)  null_mean=%.2f  fold=%s  p=%.4g"
              % (t, obs, 100.0 * obs / n, mu,
                 "-" if mu == 0 else "%.2f" % (obs / mu), p), flush=True)

    pt = os.path.join(RES, "disease_af_enrichment.tsv")
    with open(pt, "w", encoding="utf-8") as f:
        cs = ["threshold", "n_total", "n_observed", "pct_observed",
              "null_mean", "null_p95", "fold", "emp_p"]
        f.write("\t".join(cs) + "\n")
        for x in out:
            f.write("\t".join(str(x[c]) for c in cs) + "\n")
    print("[saved] %s" % pt)

    from scipy.stats import beta
    k = sum(1 for x in rows if abs(float(x["z_af"])) >= 5.45)
    lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
    summ = dict(n_genes=n, n_sig=k,
                ci95=[round(100 * lo, 3), round(100 * hi, 3)],
                thresholds=out)
    pj = os.path.join(RES, "disease_af_enrichment.json")
    with open(pj, "w", encoding="utf-8") as f:
        json.dump(summ, f, ensure_ascii=False, indent=2)
    print("[saved] %s" % pj)
    print("[ci] %d/%d = %.2f%%  95%%CI = [%.2f%%, %.2f%%]"
          % (k, n, 100.0 * k / n, 100 * lo, 100 * hi))

if __name__ == "__main__":
    main()

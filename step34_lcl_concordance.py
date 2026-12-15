# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import json
import time
import urllib.request

import numpy as np
import pandas as pd

import lcl_tabix as lt

RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
Z_STRONG = 10.0
LIMIT = int(os.environ.get("LCL_LIMIT", "0"))
DEBUG = bool(os.environ.get("LCL_DEBUG"))
PAIRS = os.path.join(RES, "lcl_concordance_pairs.tsv")
SUMM = os.path.join(RES, "lcl_concordance_summary.tsv")
MAPPOS = os.path.join(RES, "lcl_rsid_hg38.tsv")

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

def is_pal(ref, alt):
    return {ref, alt} in ({"A", "T"}, {"C", "G"})

blood = pd.read_csv(os.path.join(RES, "gtexv10_blood_leads.tsv"), sep="\t")
blood = blood.set_index("gene_id")

rows = {}
for org in ORGANS:
    d = pd.read_csv(os.path.join(RES, f"step3_{org}_mr.tsv"), sep="\t")
    d = d[(d["z_blood"].abs() >= Z_STRONG) & (d["z_tissue"].abs() >= Z_STRONG)]
    for _, r in d.iterrows():
        ensg, rsid = r["ensg"], r["rsid"]
        if ensg not in blood.index:
            continue
        b = blood.loc[ensg]
        if str(b["rsid"]) != rsid:
            continue
        if ensg in rows:
            rows[ensg]["organs"].add(org)
            continue
        rows[ensg] = dict(ensg=ensg, rsid=rsid, organs={org},
                          b_beta=float(b["beta"]), b_ref=str(b["ref"]).upper(),
                          b_alt=str(b["alt"]).upper(), b_maf=float(b["maf"]),
                          b_tpm=float(b["median_tpm"]),
                          z_blood=float(r["z_blood"]), z_tissue=float(r["z_tissue"]))
print(f"[pairs] F4+ shared-lead genes={len(rows)}", flush=True)

def load_pos():
    if os.path.exists(MAPPOS):
        return pd.read_csv(MAPPOS, sep="\t").set_index("rsid")
    ids = sorted({v["rsid"] for v in rows.values()})
    out = {}
    for i in range(0, len(ids), 150):
        chunk = ids[i:i + 150]
        body = json.dumps({"ids": chunk}).encode()
        req = urllib.request.Request(
            "https://rest.ensembl.org/variation/human",
            data=body, headers={"Content-Type": "application/json",
                                "Accept": "application/json"})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    js = json.loads(r.read())
                break
            except Exception as e:
                print(f"  REST retry {attempt}: {e}", flush=True)
                time.sleep(5)
        else:
            raise SystemExit("Ensembl REST failed")
        for rsid, v in js.items():
            if not v:
                continue
            for m in v.get("mappings", []):
                if m.get("assembly_name") == "GRCh38":
                    out[rsid] = (m["seq_region_name"], m["start"],
                                 v.get("allele_string", ""))
                    break
        print(f"  mapped {min(i+150, len(ids))}/{len(ids)}", flush=True)
        time.sleep(1)
    df = pd.DataFrame([dict(rsid=k, chrom=ch, pos=p, alleles=a)
                       for k, (ch, p, a) in out.items()])
    df.to_csv(MAPPOS, sep="\t", index=False)
    return df.set_index("rsid")

pos = load_pos()
print(f"[pos] mapped={len(pos)}/{len(rows)}", flush=True)

rd = lt.BGZFReader(lt.GZ)
ix = lt.parse_tbi(lt.fetch_tbi())
records = []
t0 = time.time()

def query_one(chrom, beg, end):
    bins, intv = ix["idx"][str(chrom)]
    lo = intv[beg >> 14] if (beg >> 14) < len(intv) else 0
    chunks = []
    for b in lt.reg2bins(beg, end):
        for cbeg, cend in bins.get(b, []):
            if cend > lo:
                chunks.append((max(cbeg, lo), cend))
    chunks.sort()
    merged = []
    for c in chunks:
        if merged and c[0] <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], c[1])
        else:
            merged.append([c[0], c[1]])
    out = []
    for cbeg, cend in merged:
        for ln in rd.iter_lines(cbeg, cend):
            fl = ln.split("\t")
            if len(fl) < 19:
                continue
            try:
                p = int(fl[2])
            except Exception:
                continue
            if beg <= p < end:
                out.append(fl)
    if DEBUG:
        print(f"DEBUGQ {chrom}:{beg}-{end} merged={len(merged)} out={len(out)}", flush=True)
    return out

for k, (ensg, v) in enumerate(sorted(rows.items())[:LIMIT or None], 1):
    rsid = v["rsid"]
    if rsid not in pos.index:
        records.append(dict(ensg=ensg, rsid=rsid, status="NO_POS"))
        continue
    pr = pos.loc[rsid]
    chrom = str(int(float(pr["chrom"])))
    p = int(pr["pos"])
    try:
        got = query_one(chrom, p, p + 1)
    except Exception as e:
        records.append(dict(ensg=ensg, rsid=rsid, status=f"ERR:{e}"))
        continue
    hit = None
    for fl in got:
        if fl[0].strip() == ensg and fl[18].strip() == rsid:
            hit = fl
            break
    if hit is None:
        if k <= 3:
            print(f"DEBUG {ensg} {rsid} got={len(got)} "
                  f"head={[ (g[0], g[18]) for g in got[:3] ]}", flush=True)
        records.append(dict(ensg=ensg, rsid=rsid, chrom=chrom, pos=p, status="NOT_IN_LCL"))
        continue
    lcl_beta, lcl_se, lcl_maf = float(hit[9]), float(hit[10]), float(hit[7])
    lcl_p = float(hit[8])
    lcl_ref, lcl_alt = hit[3].strip().upper(), hit[4].strip().upper()
    lcl_tpm = float(hit[17]) if hit[17].strip() not in ("NA", "") else float("nan")
    f = harmonize(v["b_alt"], v["b_ref"], lcl_alt)
    if f is None:
        records.append(dict(ensg=ensg, rsid=rsid, chrom=chrom, pos=p,
                            status="ALLELE_MISMATCH"))
        continue
    b_h = v["b_beta"] * f
    records.append(dict(ensg=ensg, rsid=rsid, chrom=chrom, pos=p, status="OK",
                        organ=",".join(sorted(v["organs"])),
                        gtex_blood_beta=b_h, lcl_beta=lcl_beta, lcl_se=lcl_se,
                        lcl_p=lcl_p, lcl_maf=lcl_maf, lcl_tpm=lcl_tpm,
                        gtex_blood_maf=v["b_maf"], z_blood=v["z_blood"],
                        z_tissue=v["z_tissue"],
                        palindromic=int(is_pal(v["b_ref"], v["b_alt"])),
                        concordant=int((b_h > 0) == (lcl_beta > 0))))
    if k % 50 == 0 or k == len(rows):
        el = time.time() - t0
        print(f"  {k}/{len(rows)}  {el:.0f}s  bytes={rd.bytes_fetched/1048576:.1f}MB", flush=True)

dfp = pd.DataFrame(records)
dfp.to_csv(PAIRS, sep="\t", index=False)
print(f"[pairs written] {PAIRS}  n={len(dfp)}", flush=True)
print(f"[bytes] {rd.bytes_fetched/1048576:.1f} MB", flush=True)

ok = dfp[dfp["status"] == "OK"].copy()
print(f"[status] {dfp['status'].value_counts().to_dict()}", flush=True)

def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    ph = k / n
    d = 1 + z * z / n
    c = ph + z * z / (2 * n)
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return 100 * (c - h) / d, 100 * (c + h) / d

def stratum(name, sub, note):
    n = len(sub)
    k = int(sub["concordant"].sum())
    lo, hi = wilson(k, n)
    return dict(stratum=name, n=n, concordant=k, discordant=n - k,
                concordance_pct=100 * k / n if n else float("nan"),
                ci95_low=lo, ci95_high=hi, notes=note)

srows = [
    stratum("all", ok, "all matched (gene,rsid), allele-harmonized"),
    stratum("expressed (LCL median_tpm>=1)", ok[ok["lcl_tpm"] >= 1],
            "gene expressed in LCL"),
    stratum("not expressed (median_tpm<1)", ok[ok["lcl_tpm"] < 1],
            "gene not expressed in LCL"),
    stratum("LCL eQTL p<0.05", ok[ok["lcl_p"] < 0.05], "variant is significant in LCL"),
    stratum("non-palindromic", ok[ok["palindromic"] == 0], "non-palindromic sites"),
    stratum("palindromic", ok[ok["palindromic"] == 1], "palindromic sites"),
]
s = pd.DataFrame(srows)
s.to_csv(SUMM, sep="\t", index=False)
print(s.to_string(), flush=True)
print(f"[summary written] {SUMM}", flush=True)

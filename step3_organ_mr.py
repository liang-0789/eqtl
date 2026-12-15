# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip, os, sys, math
import numpy as np
from scipy import stats

from _paths import DKD, require        # noqa: E402  (跨项目 DKD 数据目录, A11)

sys.stdout.reconfigure(encoding="utf-8")

OUTDIR = _paths.RES
EQTLGEN = os.path.join(DKD, "coloc", "eqtlgen_cis_significant.txt.gz")
EGFR = os.path.join(DKD, "coloc", "stanzick_egfr.txt.gz")

LEADS = sys.argv[1]
ORGAN = sys.argv[2] if len(sys.argv) > 2 else "organ"
Z_MAX = 100.0

require(EQTLGEN, "eQTLGen 原始文件")
require(EGFR, "eGFR 原始文件")

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def comp(s): return "".join(COMP.get(c, c) for c in s)

def flip(a1, a2, ref1, ref2):
    
    if not a1 or not a2 or not ref1 or not ref2: return None
    if ref1 == a1: return 1.0
    if ref1 == a2: return -1.0
    if ref1 == comp(a1): return -1.0
    if ref1 == comp(a2): return 1.0
    return None

gl, rsid_set, ensg_set = {}, set(), set()
with open(LEADS, encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= ix["alt"]: continue
        g = fl[ix["gene_id"]]; r = fl[ix["rsid"]]
        if not g or not r: continue
        try:
            gl[g] = dict(rsid=r, beta=float(fl[ix["beta"]]), se=float(fl[ix["se"]]),
                         p=float(fl[ix["pvalue"]]), tpm=float(fl[ix["median_tpm"]]),
                         ref=fl[ix["ref"]].upper(), alt=fl[ix["alt"]].upper())
        except Exception:
            continue
        rsid_set.add(r); ensg_set.add(g)
print(f"[GTeX] genes={len(gl):,}  unique rsid={len(rsid_set):,}", flush=True)

ensg2sym, blood = {}, {}
n_zfilter = 0
with gzip.open(EQTLGEN, "rt", encoding="utf-8", errors="replace") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    i_snp, i_a1, i_a2 = ix["SNP"], ix["AssessedAllele"], ix["OtherAllele"]
    i_z, i_g, i_gs, i_n = ix["Zscore"], ix["Gene"], ix["GeneSymbol"], ix["NrSamples"]
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= i_n: continue
        snp = fl[i_snp]
        if snp not in rsid_set: continue
        gid = fl[i_g].split(".")[0]
        if gid not in ensg_set: continue
        ensg2sym[gid] = fl[i_gs]
        try:
            z = float(fl[i_z])
        except Exception:
            continue
        if not math.isfinite(z) or abs(z) > Z_MAX:
            n_zfilter += 1
            continue
        key = (gid, snp)
        if key not in blood or abs(z) > abs(blood[key]["z"]):
            blood[key] = dict(z=z, a1=fl[i_a1].upper(), a2=fl[i_a2].upper(), n=int(fl[i_n]))
print(f"[eQTLGen] matched (gene,snp) pairs={len(blood):,}  Z膨胀过滤(|Z|>{Z_MAX:.0f})={n_zfilter}", flush=True)

need = {v["rsid"] for v in gl.values()}
egfr = {}
with gzip.open(EGFR, "rt", encoding="utf-8", errors="replace") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    i_rs, i_a1, i_a2 = ix["RSID"], ix["Allele1"], ix["Allele2"]
    i_f1, i_ef, i_se, i_pv = ix["Freq1"], ix["Effect"], ix["StdErr"], ix["P.value"]
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= i_pv: continue
        r = fl[i_rs]
        if r not in need: continue
        try:
            egfr[r] = dict(a1=fl[i_a1].upper(), a2=fl[i_a2].upper(), f1=float(fl[i_f1]),
                           eff=float(fl[i_ef]), se=float(fl[i_se]), p=float(fl[i_pv]))
        except Exception:
            continue
print(f"[eGFR] matched rsid={len(egfr):,}", flush=True)

rows = []
for gid, g in gl.items():
    r = g["rsid"]
    e = egfr.get(r)
    b = blood.get((gid, r))
    if e is None or b is None: continue
    fg = flip(g["alt"], g["ref"], e["a1"], e["a2"])
    fb = flip(b["a1"], b["a2"], e["a1"], e["a2"])
    if fg is None or fb is None: continue
    beta_y = e["eff"]
    if abs(beta_y) < 1e-15: continue
    bq_t = g["beta"] * fg
    if abs(bq_t) < 1e-15: continue
    b_t = beta_y / bq_t
    zy = beta_y / e["se"]
    zt = abs(g["beta"] / g["se"])
    se_bt = abs(b_t) * math.sqrt(1 / zy ** 2 + 1 / zt ** 2) if zy != 0 else None
    p = min(max(e["f1"], 1e-4), 1 - 1e-4)
    se_q = 1.0 / math.sqrt(2 * p * (1 - p) * b["n"])
    bq_b = b["z"] * se_q * fb
    if abs(bq_b) < 1e-15: continue
    b_b = beta_y / bq_b
    zb = abs(b["z"])
    se_bb = abs(b_b) * math.sqrt(1 / zy ** 2 + 1 / zb ** 2) if zy != 0 else None
    if not se_bt or not se_bb or se_bt <= 0 or se_bb <= 0: continue
    z_diff_old = (b_b - b_t) / math.sqrt(se_bb ** 2 + se_bt ** 2)
    var_T = (b_b - b_t) ** 2 / zy ** 2 + b_b ** 2 / zb ** 2 + b_t ** 2 / zt ** 2
    if var_T <= 0: continue
    z_diff = (b_b - b_t) / math.sqrt(var_T)
    z_eqtl = (bq_b - bq_t) / math.sqrt(se_q ** 2 + g["se"] ** 2)
    rows.append(dict(gene=ensg2sym.get(gid, gid), ensg=gid, rsid=r,
                     b_blood=b_b, se_blood=se_bb, n_blood=b["n"],
                     b_tissue=b_t, se_tissue=se_bt, tpm=g["tpm"],
                     z_egfr=zy, z_blood=zb, z_tissue=zt, z_eqtl=z_eqtl,
                     z_diff_old=z_diff_old,
                     z_diff=z_diff, p_diff=2 * (1 - stats.norm.cdf(abs(z_diff))),
                     sign_disc=(b_b * b_t < 0)))

if rows:
    ps = np.array([r["p_diff"] for r in rows])
    order = np.argsort(ps); n = len(ps)
    q = ps[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qo = np.empty(n); qo[order] = np.clip(q, 0, 1)
    for r, qq in zip(rows, qo): r["q_diff"] = float(qq)

os.makedirs(OUTDIR, exist_ok=True)
po = os.path.join(OUTDIR, f"step3_{ORGAN}_mr.tsv")
cols = ["gene","ensg","rsid","b_blood","se_blood","n_blood","b_tissue","se_tissue","tpm",
        "z_egfr","z_blood","z_tissue","z_eqtl","z_diff_old","z_diff","p_diff","q_diff","sign_disc"]
with open(po, "w", encoding="utf-8") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        fo.write("\t".join(f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, "")) for c in cols) + "\n")

disc = [r for r in rows if r["sign_disc"]]
sig = [r for r in disc if r.get("q_diff", 1) < 0.05]
print(f"\n===== {ORGAN} =====")
print(f"  paired genes        : {len(rows):,}")
print(f"  sign discordant     : {len(disc):,} ({100*len(disc)/max(len(rows),1):.1f}%)")
print(f"  FDR<0.05 discordant : {len(sig):,}")
print(f"  median n_blood      : {int(np.median([r['n_blood'] for r in rows])) if rows else 0}")
if rows:
    top = sorted(disc, key=lambda x: x.get("q_diff", 1))[:12]
    print(f"  {'gene':<12}{'b_blood':>10}{'b_tissue':>10}{'z_diff':>9}{'q_diff':>10}")
    for r in top:
        print(f"  {r['gene'][:12]:<12}{r['b_blood']:>10.4f}{r['b_tissue']:>10.4f}{r['z_diff']:>9.2f}{r.get('q_diff',1):>10.3g}")
print(f"[saved] {po}")

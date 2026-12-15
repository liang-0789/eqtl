# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip, os, math
import numpy as np
from scipy import stats

from _paths import DKD, require        # noqa: E402  (跨项目 DKD 数据目录, A11)
sys.stdout.reconfigure(encoding="utf-8")

ROOT     = _paths.BASE
RESDIR   = os.path.join(ROOT, "results")
METABDIR = os.path.join(ROOT, "data", "metab")
EQTLGEN  = os.path.join(DKD, "coloc", "eqtlgen_cis_significant.txt.gz")

ORGANS = ["kidney", "colon", "esophagus", "atrium"]
METABS = {
    "indoxyl_sulfate":  "indoxyl_sulfate.h.tsv.gz",
    "p_cresol_sulfate": "p_cresol_sulfate.h.tsv.gz",
    "TMAO":             "TMAO.h.tsv.gz",
    "butyrate":         "butyrate.h.tsv.gz",
    "cholate":          "cholate.h.tsv.gz",
    "taurocholate":     "taurocholate.h.tsv.gz",
}

Z_MAX = 100.0

require(EQTLGEN, "eQTLGen 原始文件")

ACGT = {"A", "C", "G", "T"}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def comp(s): return "".join(COMP.get(c, c) for c in s)

def flip(a1, a2, ref1, ref2):
    
    if not a1 or not a2 or not ref1 or not ref2:
        return None
    if ref1 == a1: return 1.0
    if ref1 == a2: return -1.0
    if ref1 == comp(a1): return -1.0
    if ref1 == comp(a2): return 1.0
    return None

def is_snp(a, b):
    return (a in ACGT) and (b in ACGT)

def is_palindromic(a, b):
    return (a in ACGT) and (b in ACGT) and (comp(a) == b)

organ_data = {}
need_rsid = set()
need_ensg = set()
for org in ORGANS:
    p = os.path.join(RESDIR, f"gtexv10_{org}_leads.tsv")
    d = {}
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
                d[g] = dict(rsid=r, beta=float(fl[ix["beta"]]), se=float(fl[ix["se"]]),
                            p=float(fl[ix["pvalue"]]), maf=float(fl[ix["maf"]]),
                            ref=fl[ix["ref"]].upper(), alt=fl[ix["alt"]].upper())
            except Exception:
                continue
            need_rsid.add(r); need_ensg.add(g)
    organ_data[org] = d
    print(f"[leads] {org:<10} genes={len(d):,}", flush=True)
print(f"[leads] union rsid={len(need_rsid):,}  union ENSG={len(need_ensg):,}", flush=True)

ensg2sym, blood = {}, {}
n_zfilter = 0
with gzip.open(EQTLGEN, "rt", encoding="utf-8", errors="replace") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    i_snp, i_a1, i_a2 = ix["SNP"], ix["AssessedAllele"], ix["OtherAllele"]
    i_z, i_g, i_gs, i_n = ix["Zscore"], ix["Gene"], ix["GeneSymbol"], ix["NrSamples"]
    for line in f:
        fl = line.rstrip("\n").split("\t")
        if len(fl) <= i_n:
            continue
        snp = fl[i_snp]
        if snp not in need_rsid:
            continue
        gid = fl[i_g].split(".")[0]
        if gid not in need_ensg:
            continue
        ensg2sym[gid] = fl[i_gs]
        try:
            z = float(fl[i_z])
        except Exception:
            continue
        if not math.isfinite(z) or z == 0.0:
            continue
        if abs(z) > Z_MAX:
            n_zfilter += 1
            continue
        key = (gid, snp)
        if key not in blood or abs(z) > abs(blood[key]["z"]):
            blood[key] = dict(z=z, a1=fl[i_a1].upper(), a2=fl[i_a2].upper(), n=int(fl[i_n]))
print(f"[eQTLGen] matched (gene,rsid) pairs={len(blood):,}  "
      f"Z膨胀过滤(|Z|>{Z_MAX:.0f}) 剔除记录={n_zfilter:,}", flush=True)

metab = {}
for name, fn in METABS.items():
    p = os.path.join(METABDIR, fn)
    d = {}
    n_indel = 0
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
        i_rs, i_ea, i_oa = ix["rsid"], ix["effect_allele"], ix["other_allele"]
        i_b, i_se = ix["beta"], ix["standard_error"]
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= i_se:
                continue
            r = fl[i_rs]
            if r not in need_rsid:
                continue
            ea, oa = fl[i_ea].upper(), fl[i_oa].upper()
            if not is_snp(ea, oa):
                n_indel += 1
                continue
            try:
                d[r] = dict(ea=ea, oa=oa, beta=float(fl[i_b]), se=float(fl[i_se]))
            except Exception:
                continue
    metab[name] = d
    print(f"[metab] {name:<18} matched rsid={len(d):,} (indel filtered={n_indel})", flush=True)

rows = []
n_noblood = n_notissue = n_pal = 0
for org in ORGANS:
    for gid, g in organ_data[org].items():
        r = g["rsid"]
        b = blood.get((gid, r))
        if b is None:
            n_noblood += 1
            continue
        fg = flip(g["alt"], g["ref"], b["a1"], b["a2"])
        if fg is None:
            n_notissue += 1
            continue
        maf = min(max(g["maf"], 1e-4), 1 - 1e-4)
        se_q_b = 1.0 / math.sqrt(2 * maf * (1 - maf) * b["n"])
        bq_b = b["z"] * se_q_b
        bq_t = g["beta"] * fg
        if abs(bq_b) < 1e-15 or abs(bq_t) < 1e-15:
            continue
        zt_t = g["beta"] / g["se"] if g["se"] > 0 else np.nan
        pal = is_palindromic(b["a1"], b["a2"])
        if pal:
            n_pal += 1
        for mname, md in metab.items():
            m = md.get(r)
            if m is None:
                continue
            beta_met, se_met = m["beta"], m["se"]
            if beta_met == 0.0 or not math.isfinite(beta_met) or se_met <= 0:
                continue
            fm = flip(m["ea"], m["oa"], b["a1"], b["a2"])
            if fm is None:
                continue
            beta_y = beta_met * fm
            if abs(beta_y) < 1e-15:
                continue
            b_blood  = beta_y / bq_b
            b_tissue = beta_y / bq_t
            ratio = abs(b_tissue) / abs(b_blood)
            re_met = abs(se_met / beta_met)
            se_b_blood  = abs(b_blood)  * math.sqrt(re_met ** 2 + (1.0 / abs(b["z"])) ** 2) if b["z"] != 0 else np.nan
            se_b_tissue = abs(b_tissue) * math.sqrt(re_met ** 2 + (1.0 / abs(zt_t)) ** 2) if (zt_t and math.isfinite(zt_t) and zt_t != 0) else np.nan
            Z_blood  = b_blood  / se_b_blood  if (se_b_blood  and math.isfinite(se_b_blood)  and se_b_blood  > 0) else np.nan
            Z_tissue = b_tissue / se_b_tissue if (se_b_tissue and math.isfinite(se_b_tissue) and se_b_tissue > 0) else np.nan
            sign_disagree = (b_blood * b_tissue < 0)
            sig_blood  = (math.isfinite(Z_blood)  and abs(Z_blood)  >= 1.96)
            sig_tissue = (math.isfinite(Z_tissue) and abs(Z_tissue) >= 1.96)
            rows.append(dict(organ=org, gene=gid, rsid=r, metabolite=mname,
                             b_blood=b_blood, b_tissue=b_tissue,
                             Z_blood=Z_blood, Z_tissue=Z_tissue, ratio=ratio,
                             sign_disagree=sign_disagree,
                             sig_blood=sig_blood, sig_tissue=sig_tissue,
                             palindromic=pal))
print(f"[calc] no blood match={n_noblood:,}  tissue-align fail={n_notissue:,}  palindromic(lead)={n_pal:,}", flush=True)
print(f"[calc] detail rows={len(rows):,}", flush=True)

os.makedirs(RESDIR, exist_ok=True)
detail_path = os.path.join(RESDIR, "E7_metabolite_MR.tsv")
cols = ["organ", "gene", "rsid", "metabolite", "b_blood", "b_tissue",
        "Z_blood", "Z_tissue", "ratio", "sign_disagree",
        "sig_blood", "sig_tissue", "palindromic"]
def fmt(v):
    if isinstance(v, bool): return "True" if v else "False"
    if isinstance(v, float):
        return "nan" if not math.isfinite(v) else f"{v:.6g}"
    return str(v)
with open(detail_path, "w", encoding="utf-8") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        fo.write("\t".join(fmt(r[c]) for c in cols) + "\n")
print(f"[saved] {detail_path}", flush=True)

def disc_among_both_sig(sub):
    
    both = [r for r in sub if r["sig_blood"] and r["sig_tissue"]]
    if not both:
        return None, 0, 0
    d = sum(1 for r in both if r["sign_disagree"])
    return d / len(both), d, len(both)

def grp_stats(sub):
    n = len(sub)
    if n == 0:
        return None
    disc = np.array([r["sign_disagree"] for r in sub])
    ratios = np.array([r["ratio"] for r in sub], dtype=float)
    ratios = ratios[np.isfinite(ratios)]
    one_sig = np.array([(r["sig_blood"] != r["sig_tissue"]) for r in sub])
    zb = np.array([r["Z_blood"] for r in sub], dtype=float)
    zt = np.array([r["Z_tissue"] for r in sub], dtype=float)
    ok = np.isfinite(zb) & np.isfinite(zt)
    if ok.sum() >= 3 and np.std(zb[ok]) > 0 and np.std(zt[ok]) > 0:
        rho = stats.spearmanr(zb[ok], zt[ok]).correlation
    else:
        rho = np.nan
    rb_rate, rb_d, rb_n = disc_among_both_sig(sub)
    seen = set(); dedup = []
    for r in sub:
        k = (r["organ"], r["gene"])
        if k in seen:
            continue
        seen.add(k); dedup.append(r)
    rg_rate, rg_d, rg_n = disc_among_both_sig(dedup)
    return dict(
        n=n,
        disc_rate=float(disc.mean()),
        ratio_med=float(np.median(ratios)) if len(ratios) else np.nan,
        ratio_q1=float(np.percentile(ratios, 25)) if len(ratios) else np.nan,
        ratio_q3=float(np.percentile(ratios, 75)) if len(ratios) else np.nan,
        one_sig_rate=float(one_sig.mean()),
        rho=float(rho) if np.isfinite(rho) else np.nan,
        rb_rate=rb_rate if rb_rate is not None else np.nan,
        rb_d=rb_d, rb_n=rb_n,
        rg_rate=rg_rate if rg_rate is not None else np.nan,
        rg_d=rg_d, rg_n=rg_n,
    )

summary_rows = []
for org in ORGANS:
    for mname in METABS:
        base = [r for r in rows if r["organ"] == org and r["metabolite"] == mname]
        for snp_set, sub in (("all", base),
                             ("non_palindromic", [x for x in base if not x["palindromic"]])):
            s = grp_stats(sub)
            if s is None:
                continue
            summary_rows.append(dict(organ=org, metabolite=mname, snp_set=snp_set, **s))

sum_path = os.path.join(RESDIR, "E7_summary.tsv")
scols = ["organ", "metabolite", "snp_set", "n", "sign_disagree_rate",
         "ratio_median", "ratio_q1", "ratio_q3", "one_sig_other_not_rate",
         "disc_among_both_sig_row", "disc_among_both_sig_gene", "spearman_Z"]
with open(sum_path, "w", encoding="utf-8") as fo:
    fo.write("\t".join(scols) + "\n")
    for r in summary_rows:
        fo.write("\t".join([
            r["organ"], r["metabolite"], r["snp_set"], str(r["n"]),
            f"{r['disc_rate']:.4f}", f"{r['ratio_med']:.4g}", f"{r['ratio_q1']:.4g}",
            f"{r['ratio_q3']:.4g}", f"{r['one_sig_rate']:.4f}",
            f"{r['rb_rate']:.4f}", f"{r['rg_rate']:.4f}", f"{r['rho']:.4f}"]) + "\n")
print(f"[saved] {sum_path}", flush=True)

print("\n===== E7 全局 =====")
print(f"  明细行数            : {len(rows):,}")
all_disc = np.mean([r['sign_disagree'] for r in rows]) if rows else np.nan
all_one = np.mean([(r['sig_blood'] != r['sig_tissue']) for r in rows]) if rows else np.nan
all_ratio = np.array([r['ratio'] for r in rows], dtype=float)
all_ratio = all_ratio[np.isfinite(all_ratio)]
print(f"  sign 不一致率       : {all_disc*100:.2f}%   (恒等式校验, 期望≈13.4%)")
print(f"  ratio 中位数 [IQR]  : {np.median(all_ratio):.3f} [{np.percentile(all_ratio,25):.3f}, {np.percentile(all_ratio,75):.3f}]")
print(f"  一臂显著另一臂不显著 : {all_one*100:.2f}%")
print(f"  ratio>10 占比        : {np.mean(all_ratio > 10)*100:.2f}%")
print(f"  回文 SNP 明细行占比  : {np.mean([r['palindromic'] for r in rows])*100:.2f}%")
rb_rate, rb_d, rb_n = disc_among_both_sig(rows)
seen = set(); dedup = []
for r in rows:
    k = (r["organ"], r["gene"])
    if k in seen: continue
    seen.add(k); dedup.append(r)
rg_rate, rg_d, rg_n = disc_among_both_sig(dedup)
print(f"  disc_among_both_sig_row  : {rb_d}/{rb_n} = {rb_rate*100:.2f}%")
print(f"  disc_among_both_sig_gene : {rg_d}/{rg_n} = {rg_rate*100:.2f}%")

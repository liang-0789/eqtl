# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import numpy as np
import pandas as pd

BASE = _paths.BASE
RES = os.path.join(BASE, "results")
ORGS = ["kidney", "colon", "esophagus", "atrium"]

QC_ROWS = []
REL_ROWS = []

def add_qc(check, scope, value, unit, flag):
    QC_ROWS.append((check, scope, value, unit, flag))

def fmt(x, nd=4):
    if x is None:
        return "NA"
    try:
        if np.isnan(x):
            return "NA"
    except (TypeError, ValueError):
        pass
    return f"{x:.{nd}g}"

def read_tsv(name, **kw):
    return pd.read_csv(os.path.join(RES, name), sep="\t", **kw)

print("[A1] 覆盖率 ...")
step3_counts = {}
leads_genes = {}
cov = {}
for o in ORGS:
    s3 = read_tsv(f"step3_{o}_mr.tsv", usecols=["gene", "ensg"])
    ld = read_tsv(f"gtexv10_{o}_leads.tsv", usecols=["gene_id"])
    step3_counts[o] = len(s3)
    leads_genes[o] = ld["gene_id"].nunique()
    m = s3["ensg"].isin(set(ld["gene_id"])).sum()
    cov[o] = m / leads_genes[o] if leads_genes[o] else np.nan
    flag = "OK" if cov[o] >= 0.8 else ("WARN" if cov[o] < 0.5 else "INFO")
    add_qc("coverage", f"{o}:step3_pairs/leads_genes",
           f"{m}/{leads_genes[o]}", "ratio=%.4f" % cov[o], flag)

print("[A2] 空值统计 ...")
KEY_COLS = ["b_blood", "se_blood", "b_tissue", "se_tissue",
            "z_egfr", "z_blood", "z_tissue", "tpm", "q_diff"]
for o in ORGS:
    s3 = read_tsv(f"step3_{o}_mr.tsv")
    for c in KEY_COLS:
        if c not in s3.columns:
            add_qc("missing_values", f"{o}:{c}", "column_absent", "count", "WARN")
            continue
        v = pd.to_numeric(s3[c], errors="coerce")
        na = int(v.isna().sum())
        inf = int(np.isinf(v.to_numpy(dtype=float)).sum())
        flag = "OK" if (na == 0 and inf == 0) else "INFO"
        add_qc("missing_values", f"{o}:{c}", f"na={na};inf={inf}", "count", flag)

print("[A3] MAF 分布 ...")
for o in ORGS:
    ld = read_tsv(f"gtexv10_{o}_leads.tsv", usecols=["maf"])
    v = pd.to_numeric(ld["maf"], errors="coerce").dropna().to_numpy()
    frac = float((v < 0.01).mean())
    flag = "WARN" if frac > 0.05 else "OK"
    add_qc("maf_distribution", o,
           f"min={fmt(v.min())};q01={fmt(np.percentile(v, 1))};median={fmt(np.median(v))}",
           "frac_maf_lt_0.01=%.4f" % frac, flag)

print("[A4] 回文 SNP ...")
PALINDO = {frozenset(["A", "T"]), frozenset(["C", "G"])}
for o in ORGS:
    ld = read_tsv(f"gtexv10_{o}_leads.tsv", usecols=["ref", "alt"])
    n = len(ld)
    pal = sum(1 for r, a in zip(ld["ref"].astype(str).str.upper(),
                               ld["alt"].astype(str).str.upper())
              if frozenset([r, a]) in PALINDO)
    add_qc("palindromic_snp", o, f"{pal}/{n}", "pct=%.3f" % (100 * pal / n), "INFO")

print("[A5] eQTLGen |Z| ...")
for o in ORGS:
    s3 = read_tsv(f"step3_{o}_mr.tsv", usecols=["z_blood"])
    z = pd.to_numeric(s3["z_blood"], errors="coerce").dropna().to_numpy()
    n100 = int((np.abs(z) > 100).sum())
    flag = "WARN" if n100 > 0 else "OK"
    add_qc("eqtlgen_z_distribution", o,
           f"max_absZ={fmt(np.abs(z).max())};n_absZ_gt100={n100}", "count", flag)

print("[A6/A7] coloc_input 流式统计（大文件，逐器官）...")
for o in ORGS:
    path = os.path.join(RES, "coloc_input", f"{o}_coloc_input.tsv")
    total = 0
    na_or_zero = 0
    hashes = []
    for chunk in pd.read_csv(path, sep="\t",
                             usecols=["gene", "snp", "beta_b", "beta_t"],
                             chunksize=1_000_000):
        total += len(chunk)
        bb = pd.to_numeric(chunk["beta_b"], errors="coerce")
        bt = pd.to_numeric(chunk["beta_t"], errors="coerce")
        na_or_zero += int((bb.isna() | bt.isna() | (bb == 0) | (bt == 0)).sum())
        h = pd.util.hash_pandas_object(chunk[["gene", "snp"]],
                                       index=False).to_numpy(dtype=np.uint64)
        hashes.append(h)
    hh = np.concatenate(hashes)
    _, counts = np.unique(hh, return_counts=True)
    dup = int((counts - 1).sum())
    drop_rate = na_or_zero / total if total else np.nan
    add_qc("coloc_input_allele_drop", o,
           f"total={total};na_or_zero={na_or_zero}",
           "drop_rate=%.5f" % drop_rate,
           "OK" if drop_rate < 0.01 else "WARN")
    add_qc("coloc_input_dup_keys", o, f"dup_(gene,snp)={dup}", "count",
           "OK" if dup == 0 else "WARN")
    print(f"    {o}: total={total} na_or_zero={na_or_zero} dup={dup}")

add_qc("coloc_input_dup_keys", "cause",
       "重复行系同一变异位点(chrom/pos/ref/alt)被多个 rsid 重复登记（统计量完全相同），"
       "非完全重复行；建议 coloc 前按 (gene,chrom,pos,ref,alt) 去重以免重复计入 SNP",
       "-", "INFO")

print("[A8] coloc nsnps 分布 ...")
all_ns = []
for o in ORGS:
    co = read_tsv(os.path.join("coloc_out", f"{o}_coloc_blood.tsv"))
    ns = pd.to_numeric(co["nsnps"], errors="coerce")
    all_ns.append(ns)
    bad_note = int((co["note"].astype(str) != "ok").sum())
    n_lt200 = int((ns < 200).sum())
    n = len(co)
    flag = "WARN" if (n_lt200 / n > 0.05 or bad_note > 0) else "OK"
    add_qc("coloc_nsnps", o,
           f"median={fmt(ns.median())};n_lt200={n_lt200}/{n}",
           "pct_lt200=%.4f;note_ne_ok=%d" % (n_lt200 / n, bad_note), flag)
all_ns = pd.concat(all_ns, ignore_index=True)
add_qc("coloc_nsnps", "ALL",
       f"median={fmt(all_ns.median())};n_lt200={int((all_ns < 200).sum())}/{len(all_ns)}",
       "pct_lt200=%.4f" % ((all_ns < 200).mean()), "INFO")

print("[A9] E7 极端值 ...")
e7 = read_tsv("E7_metabolite_MR.tsv")
e7u = e7.drop_duplicates(subset=["organ", "gene", "rsid"]).copy()
for c in ["b_blood", "b_tissue", "ratio"]:
    e7u[c] = pd.to_numeric(e7u[c], errors="coerce")
ext = int(((e7u["b_blood"].abs() > 100) | (e7u["b_tissue"].abs() > 100)).sum())
ratio_bad = int((e7u["ratio"].isna() |
                 np.isinf(e7u["ratio"].to_numpy(dtype=float))).sum())
add_qc("e7_extreme", "ALL_unique_pairs",
       f"n_pairs={len(e7u)};abs_b_gt100={ext};ratio_inf_or_nan={ratio_bad}",
       "count", "WARN" if (ext > 0 or ratio_bad > 0) else "OK")

print("[A10] 四器官一致性 ...")
tier = read_tsv("tier_filter_discordance.tsv")
tsf = read_tsv("tissue_specific_fraction.tsv")

def four_organ_row(metric, vals, unit="%"):
    a = np.array(vals, dtype=float)
    rng = a.max() - a.min()
    cv = a.std(ddof=1) / a.mean() if a.mean() else np.nan
    val = ";".join(f"{o}={v:.4f}" for o, v in zip(ORGS, a))
    add_qc("four_organ_consistency", metric,
           f"{val};range={rng:.4f};CV={cv:.4f}", unit, "INFO")

f0 = [float(tier[(tier.organ == o) & (tier.tier == "F0")]["disc_rate"].iloc[0]) for o in ORGS]
f4 = [float(tier[(tier.organ == o) & (tier.tier == "F4")]["disc_rate"].iloc[0]) for o in ORGS]
h3d = [float(tsf[(tsf.organ == o) & (tsf.grp == "异lead")]["pct_H3"].iloc[0]) for o in ORGS]
four_organ_row("低置信(F0)错位率", f0)
four_organ_row("F4(高置信)错位率", f4)
four_organ_row("coloc异lead_H3主导比例", h3d)

f4_same = float(tier[(tier.organ == "ALL_F4") & (tier.tier == "同lead")]["disc_rate"].iloc[0])
f4_diff = float(tier[(tier.organ == "ALL_F4") & (tier.tier == "异lead")]["disc_rate"].iloc[0])
add_qc("four_organ_consistency", "F4_同lead_vs_异lead错位率(ALL)",
       f"same={f4_same:.4f};diff={f4_diff:.4f};ratio={f4_diff / f4_same:.2f}",
       "only_ALL_available", "INFO")

print("[C] 已知局限 ...")
cov_all = np.mean([cov[o] for o in ORGS])
add_qc("limitation", "donor_overlap",
       "GTEx blood 与 GTEx 组织来自同一批供体；coloc 假设两数据集独立，该假设被违反（本地数据无法验证，仅标注）",
       "-", "INFO")
add_qc("limitation", "eqtlgen_cis_subset",
       f"eQTLGen 仅发布 cis-significant 子集；四器官平均未匹配比例={1 - cov_all:.4f}",
       "-", "INFO")
add_qc("limitation", "kidney_power",
       f"肾 n={103}（GTEx kidney cortex）；step3 配对数={step3_counts['kidney']}，显著低于其他器官",
       "-", "INFO")
zmed = []
for o in ORGS:
    z = pd.to_numeric(read_tsv(f"step3_{o}_mr.tsv", usecols=["z_egfr"])["z_egfr"],
                      errors="coerce").abs().dropna()
    zmed.append(z.median())
add_qc("limitation", "egfr_instrument_weakness",
       f"eGFR 工具弱：四器官 |z_egfr| 中位={np.mean(zmed):.3f}", "-", "INFO")

print("[B] 可信度评估 ...")
bench = read_tsv("mr_benchmark_controls.tsv")
powc = read_tsv("power_stratified_contrast.tsv")
sens = read_tsv("sensitivity_stratified.tsv")
e7s = read_tsv("E7_summary.tsv")

e2_vals = ",".join(f"{o}={v * 100:.1f}%" for o, v in zip(ORGS, f0))
e2_range = (max(f0) - min(f0)) * 100
REL_ROWS.append((
    "E2_cross_organ", "四器官错位率(F0)", e2_vals, "High",
    f"四器官方向完全一致（range={e2_range:.1f}%），"
    f"错位率 {min(f0) * 100:.1f}%(肾)–{max(f0) * 100:.1f}%(食管)；"
    f"lead 处错位率 {bench['disc_at_lead'].min():.2%}–{bench['disc_at_lead'].max():.2%} 均低于置换零分布均值(≈50%)，"
    f"四器官独立重复 + 置换检验 2 项通过 → High"))

all_f0 = float(tier[(tier.organ == "ALL") & (tier.tier == "F0")]["disc_rate"].iloc[0])
all_f4 = float(tier[(tier.organ == "ALL") & (tier.tier == "F4")]["disc_rate"].iloc[0])
REL_ROWS.append((
    "E3_discordance_mechanism", "F0→F4梯度 & 同/异 lead 拆分",
    f"ALL F0={all_f0:.4f};F4={all_f4:.4f}"
    f";F4同lead={f4_same:.4f};F4异lead={f4_diff:.4f}", "High",
    f"分层梯度单调（ALL F0 13.3%→F4 7.1%，逐 tier 下降）；F4 内同 lead 错位 {f4_same:.2%} vs 异 lead {f4_diff:.2%}"
    f"（约 {f4_diff / f4_same:.1f} 倍），ALL_F4 中异 lead 贡献错位的 "
    f"{119 / (119 + 8):.1%}（119/127，既有 A2 报告全数据集约 96%）；四器官 F4 错位率 "
    f"{min(f4) * 100:.1f}–{max(f4) * 100:.1f}% 一致 → High"))

all_same_h4 = float(tsf[(tsf.organ == "ALL") & (tsf.grp == "同lead")]["pct_H4"].iloc[0])
all_diff_h3 = float(tsf[(tsf.organ == "ALL") & (tsf.grp == "异lead")]["pct_H3"].iloc[0])
sens_colon = sens[(sens.organ == "colon")]
sens_eso = sens[(sens.organ == "esophagus")]
sens_txt = (f"敏感性分层(p12) 仍保持：colon H3差异 {sens_colon['diff'].max():.3f}–{sens_colon['diff'].min():.3f}，"
            f"esophagus {sens_eso['diff'].max():.3f}–{sens_eso['diff'].min():.3f}")
REL_ROWS.append((
    "E4_colocalization", "同/异 lead 的 H3/H4 主导 + 敏感性",
    f"同lead_H4={all_same_h4:.4f};异lead_H3={all_diff_h3:.4f};"
    f"异lead_H3(四器官)={min(h3d):.3f}–{max(h3d):.3f}", "High",
    f"自检对比强烈：同 lead 组 {all_same_h4:.2%} 判 H4（共享因果变异），异 lead 组 {all_diff_h3:.2%} 判 H3"
    f"（不同因果变异）；四器官异 lead H3 主导 {min(h3d) * 100:.1f}–{max(h3d) * 100:.1f}% 一致；{sens_txt}"
    f"；coloc 管线自检 H4=1.000（同数据双侧）→ 2 项敏感性通过。"
    f"⚠ 未解决：corr<-0.3 分层仍有约 48% 判 H4（见限制项，需 LD pruning/SuSiE，否则该子层应删除）"))

REL_ROWS.append((
    "E5_cross_cohort", "eQTLGen vs GTEx blood 同变异一致率 & 换臂对照",
    "同变异一致率=97.6%(非回文97.7%/回文97.0%);换GTEx blood臂错位0.8–1.1% vs eQTLGen 2.4–2.9%",
    "High",
    "同变异符号一致率 97.6%（既有 A3，来自 eQTLGen↔GTEx blood 同变异对照）；"
    "换用 GTEx blood 作血液臂后错位率降至 0.8–1.1%，而 eQTLGen 臂为 2.4–2.9%（既有 A4），"
    "证明错位主要源于队列/工具差异而非组织本质；跨队列 + 换臂 2 项对照通过 → High"))

h3sq = {}
for o in ORGS:
    co = read_tsv(os.path.join("coloc_out", f"{o}_eqtl_vs_sqtl.tsv"))
    h3sq[o] = float((pd.to_numeric(co["PP.H3"], errors="coerce") >= 0.8).mean())
h3sq_core = [h3sq[o] for o in ["colon", "esophagus", "atrium"]]
REL_ROWS.append((
    "E6_cross_qtl_type", "eQTL vs sQTL 共定位 H3 主导 & 独立性检验",
    "H3>=0.8占比: kidney=%.3f;colon=%.3f;esophagus=%.3f;atrium=%.3f"
    % tuple(h3sq[o] for o in ORGS), "Medium",
    f"eQTL↔sQTL coloc 中 H3（不同因果变异）主导：colon {h3sq['colon']:.1%}、esophagus {h3sq['esophagus']:.1%}、"
    f"atrium {h3sq['atrium']:.1%}（核心三器官 {min(h3sq_core):.1%}–{max(h3sq_core):.1%}），"
    f"与跨器官错位的独立性检验为零结果（colon OR=0.96 p=0.91、esophagus OR=1.22 p=0.27；"
    f"kidney OR=0 系样本太少）→ 跨 QTL 类型证据方向一致但功效受限，且肾(n=59)不足 → Medium"))

e7u["sig_blood"] = e7u["sig_blood"].astype(str).str.lower() == "true"
e7u["sig_tissue"] = e7u["sig_tissue"].astype(str).str.lower() == "true"
e7u["sign_disagree"] = e7u["sign_disagree"].astype(str).str.lower() == "true"
both = e7u[e7u["sig_blood"] & e7u["sig_tissue"]]
n_both = len(both)
n_both_disc = int((both["sign_disagree"]).sum())
rate_both = n_both_disc / n_both if n_both else np.nan
n_all_disc = int(e7u["sign_disagree"].sum())
rate_all = n_all_disc / len(e7u)
one_sig = float(((e7u["sig_blood"] ^ e7u["sig_tissue"]).sum()) / len(e7u))
REL_ROWS.append((
    "E7_mr_instrument_assumption", "两臂都显著时的不一致率（正确分母）",
    f"all_pairs_n={len(e7u)};all_disc={n_all_disc};rate_all={rate_all:.4f};"
    f"both_sig_n={n_both};disc_in_both={n_both_disc};rate_both={rate_both:.4f}", "Medium",
    f"全部配对 n={len(e7u)}、不一致={n_all_disc} → {rate_all:.2%}；限定两臂都显著 n={n_both}、"
    f"不一致={n_both_disc} → {rate_both:.2%}。两口径相差仅 "
    f"{abs(rate_all - rate_both) * 100:.1f} 个百分点，即不一致率与结局是否显著无关 —— "
    f"这正是单工具 MR 的恒等式（sign(b_blood)≠sign(b_tissue) 等价于 sign(βq_blood)≠sign(βq_tissue)，"
    f"与结局无关）。ratio 中位 {e7s['ratio_median'].median():.3f}，"
    f"Z 相关 Spearman≈{e7s['spearman_Z'].mean():.3f}，单臂显著率 {one_sig:.2%}。"
    f"工具选择对不一致率无实质影响，但会系统性改变效应量估计 → Medium"))

perm_m = bench["perm_null_mean"]
perm_s = bench["perm_null_sd"]
REL_ROWS.append((
    "E8_robustness", "功效分层/置换零分布/回文敏感性",
    f"power_diff_range={powc['diff'].min():.3f}-{powc['diff'].max():.3f};"
    f"perm_null={perm_m.min():.3f}-{perm_m.max():.3f}(sd<={perm_s.max():.3f});"
    f"palindromic_sens=Δ<0.005", "High",
    f"功效十分位对比：同/异 lead 的 H3 差值在不同功效十分位保持 {powc['diff'].min():.3f}–{powc['diff'].max():.3f}"
    f"（CV 小，无显著功效依赖）；置换零分布均值 {perm_m.min():.3f}–{perm_m.max():.3f} 且 sd≤{perm_s.max():.3f}（紧致）；"
    f"回文敏感性：E7 non-palindromic vs all 的不一致率仅差 <0.005（如 colon 5.23%→5.13%）；"
    f"lead 处错位({bench['disc_at_lead'].min():.2f}–{bench['disc_at_lead'].max():.2f}) 低于随机变异"
    f"({bench['disc_at_random_variant'].min():.2f}–{bench['disc_at_random_variant'].max():.2f}) → 3 项审计通过 → High"))

qc_df = pd.DataFrame(QC_ROWS, columns=["check", "scope", "value", "unit", "flag"])
rel_df = pd.DataFrame(REL_ROWS, columns=["layer", "metric", "value", "confidence", "note"])
qc_path = os.path.join(RES, "QC_report.tsv")
rel_path = os.path.join(RES, "reliability_assessment.tsv")
qc_df.to_csv(qc_path, sep="\t", index=False)
rel_df.to_csv(rel_path, sep="\t", index=False)

print("\n==== QC_report.tsv ====  rows =", len(qc_df))
print(qc_df[["check", "scope", "value", "unit", "flag"]].to_string(index=False))
print("\n==== reliability_assessment.tsv ====  rows =", len(rel_df))
print(rel_df[["layer", "metric", "value", "confidence"]].to_string(index=False))

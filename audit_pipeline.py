# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip, math, os, sys, time, traceback
import numpy as np
import pyarrow.parquet as pq
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
DAT = _paths.DATA
DK  = _paths.DKD
EQT   = os.path.join(DK, "coloc", "eqtlgen_cis_significant.txt.gz")
EGFRF = os.path.join(DK, "coloc", "stanzick_egfr.txt.gz")
CCP   = os.path.join(DAT, "QTD000226.cc.parquet")
LEADC = os.path.join(RES, "gtexv10_colon_leads.tsv")
LEADE = os.path.join(RES, "gtexv10_esophagus_leads.tsv")
OUTC  = os.path.join(RES, "step3_colon_mr.tsv")
OUTE  = os.path.join(RES, "step3_esophagus_mr.tsv")
S1    = os.path.join(RES, "step1_blood_vs_kidney.tsv")

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def comp(s): return "".join(COMP.get(c, c) for c in s)

def flip(a1, a2, ref1, ref2):
    if not a1 or not a2 or not ref1 or not ref2: return None
    if ref1 == a1: return 1.0
    if ref1 == a2: return -1.0
    if ref1 == comp(a1): return -1.0
    if ref1 == comp(a2): return 1.0
    return None

def tsv_rows(path):
    out = []
    with open(path, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) < len(hdr): fl += [""] * (len(hdr) - len(fl))
            out.append({c: fl[ix[c]] for c in hdr})
    return out

def bh_fdr(ps):
    ps = np.asarray(ps, float); n = len(ps); order = np.argsort(ps)
    q = ps[order] * n / (np.arange(n) + 1.0)
    q = np.minimum.accumulate(q[::-1])[::-1]
    o = np.empty(n); o[order] = np.clip(q, 0, 1)
    return o

T0 = time.time()
def part(name):
    print("\n" + "=" * 72 + "\n[%s]  t=%.1f min" % (name, (time.time() - T0) / 60), flush=True)

try:
    part("Part0 原始文件格式与语义")

    for lp in (LEADC, LEADE):
        with open(lp, encoding="utf-8") as f:
            h = f.readline().rstrip("\n"); l1 = f.readline().rstrip("\n"); l2 = f.readline().rstrip("\n")
        print("--", os.path.basename(lp), "--")
        print("HDR:", h)
        print("L1 :", l1)
        print("L2 :", l2)

    for lp in (LEADC, LEADE):
        bad = 0; n = 0
        with open(lp, encoding="utf-8") as f:
            f.readline()
            for line in f:
                n += 1
                if "nan" in line.lower(): bad += 1
        print("%s rows=%d  含nan行=%d" % (os.path.basename(lp), n, bad))

    md = pq.ParquetFile(CCP).metadata
    names = [md.schema.column(i).name for i in range(len(md.schema.names))]
    print("colon cc parquet rows=%s row_groups=%d" % (f"{md.num_rows:,}", md.num_row_groups))
    for col in ["pvalue", "beta", "se", "maf", "median_tpm"]:
        if col in names:
            j = names.index(col); mn = []; mx = []
            for i in range(md.num_row_groups):
                st = md.row_group(i).column(j).statistics
                if st is not None and st.has_min_max:
                    mn.append(st.min); mx.append(st.max)
            if mn:
                print("  %s: min=%.4g  max=%.4g  (统计非空 row_groups=%d/%d)" % (col, min(mn), max(mx), len(mn), md.num_row_groups))

    s1 = tsv_rows(S1)
    ing = sum(1 for r in s1 if r["in_gtex"] == "True")
    bk = sum(1 for r in s1 if r["b_kidney"] != "")
    print("step1(v8肾): rows=%d  in_gtex=True:%d  b_kidney非空:%d" % (len(s1), ing, bk))

    try:
        import urllib.request, re
        req = urllib.request.Request("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8_beta/",
                                     headers={"User-Agent": "Mozilla/5.0"})
        html = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "replace")
        links = re.findall(r'href="([^"]+)"', html)
        links = [l for l in links if not l.startswith("?") and not l.startswith("/")]
        print("r8_beta 根目录:", links[:40])
    except Exception as e:
        print("FTP 文档探针失败:", e)

except Exception:
    traceback.print_exc()

try:
    part("Part1 z_diff 方差公式蒙特卡洛")
    rng = np.random.default_rng(7)
    n = 400000
    bq_b_t, bq_t_t, by_t = 0.20, -0.15, -0.010
    se_bq_b, se_bq_t, se_y = 0.025, 0.030, 0.005
    Y = rng.normal(by_t, se_y, n)
    Qb = rng.normal(bq_b_t, se_bq_b, n)
    Qt = rng.normal(bq_t_t, se_bq_t, n)
    bb = Y / Qb; bt = Y / Qt; d = bb - bt
    emp_var = float(np.var(d))
    robust = float(1.4826 * np.median(np.abs(d - np.median(d)))) ** 2
    zy, zb, zt = 2.0, 8.0, 5.0
    bb0 = by_t / bq_b_t; bt0 = by_t / bq_t_t
    varS = (bb0 ** 2 + bt0 ** 2) / zy ** 2 + bb0 ** 2 / zb ** 2 + bt0 ** 2 / zt ** 2
    varT = (bb0 - bt0) ** 2 / zy ** 2 + bb0 ** 2 / zb ** 2 + bt0 ** 2 / zt ** 2
    print("设定: bq_b=%.2f bq_t=%.2f beta_y=%.3f  (zy=2, zb=8, zt=5)" % (bq_b_t, bq_t_t, by_t))
    print("  蒙特卡洛 Var(b_b-b_t)        = %.3e   (稳健估计 %.3e)" % (emp_var, robust))
    print("  step3 现用公式 varS          = %.3e" % varS)
    print("  delta-method 正确式 varT     = %.3e" % varT)
    print("  z_old/z_T 尺度之比           = %.2f  (>1 表示现用公式高估显著性)" % math.sqrt(emp_var / varS))

except Exception:
    traceback.print_exc()

lead = {}
try:
    with open(LEADC, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            lead[fl[ix["gene_id"]]] = dict(
                rsid=fl[ix["rsid"]], beta=float(fl[ix["beta"]]), se=float(fl[ix["se"]]),
                p=float(fl[ix["pvalue"]]), maf=float(fl[ix["maf"]]), tpm=float(fl[ix["median_tpm"]]),
                ref=fl[ix["ref"]].upper(), alt=fl[ix["alt"]].upper())
except Exception:
    traceback.print_exc()

leade = {}
try:
    with open(LEADE, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            leade[fl[ix["gene_id"]]] = dict(rsid=fl[ix["rsid"]], ref=fl[ix["ref"]].upper(), alt=fl[ix["alt"]].upper())
except Exception:
    traceback.print_exc()

outc = tsv_rows(OUTC)
oute = tsv_rows(OUTE)
out_by_gene = {r["gene"]: r for r in outc}
print("\n[load] colon rows=%d  esophagus rows=%d  leads=%d/%d" % (len(outc), len(oute), len(lead), len(leade)), flush=True)

rsids_full = {r["rsid"] for r in outc}
rsids_extra = {"rs9895661", "rs77924615", "rs6420094"}
rsids2 = rsids_full | rsids_extra

blood = {}
dup_blood = 0
part("扫描 eQTLGen (rsid过滤 %d 个) ..." % len(rsids2))
try:
    with gzip.open(EQT, "rt", encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
        i_snp = ix["SNP"]; i_g = ix["Gene"]; i_z = ix["Zscore"]; i_a1 = ix["AssessedAllele"]
        i_a2 = ix["OtherAllele"]; i_n = ix["NrSamples"]; i_ch = ix["SNPChr"]; i_pos = ix["SNPPos"]
        i_p = ix["Pvalue"]; i_fdr = ix["FDR"]
        for line in f:
            fl0 = line.split("\t", 2)
            if fl0[1] not in rsids2: continue
            fl = line.rstrip("\n").split("\t")
            gid = fl[i_g].split(".")[0]
            key = (gid, fl[i_snp])
            if key in blood: dup_blood += 1
            blood.setdefault(key, []).append(dict(z=float(fl[i_z]), a1=fl[i_a1].upper(), a2=fl[i_a2].upper(),
                                                  n=int(fl[i_n]), ch=fl[i_ch], pos=fl[i_pos],
                                                  p=fl[i_p], fdr=fl[i_fdr]))
    print("eQTLGen 命中 (gene,snp) 键=%d  重复键=%d" % (len(blood), dup_blood), flush=True)
except Exception:
    traceback.print_exc()

egfr = {}
dup_egfr_rows = 0
part("扫描 eGFR GWAS ...")
try:
    with gzip.open(EGFRF, "rt", encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
        i_rs = ix["RSID"]; i_a1 = ix["Allele1"]; i_a2 = ix["Allele2"]; i_f1 = ix["Freq1"]
        i_ef = ix["Effect"]; i_se = ix["StdErr"]; i_p = ix["P.value"]; i_ch = ix["chr"]; i_pos = ix["pos"]
        for line in f:
            fl0 = line.split("\t", 14)
            if fl0[14].rstrip("\n") not in rsids2: continue
            fl = line.rstrip("\n").split("\t")
            rs = fl[i_rs]
            if rs in egfr: dup_egfr_rows += 1
            egfr[rs] = dict(a1=fl[i_a1].upper(), a2=fl[i_a2].upper(), f1=float(fl[i_f1]),
                            eff=float(fl[i_ef]), se=float(fl[i_se]), p=float(fl[i_p]),
                            ch=fl[i_ch], pos=fl[i_pos])
    print("eGFR 命中 rsid=%d  重复rsid行=%d" % (len(egfr), dup_egfr_rows), flush=True)
except Exception:
    traceback.print_exc()

def calc(gene, ensg, rsid):
    g = lead.get(ensg); e = egfr.get(rsid); bl = blood.get((ensg, rsid))
    if not g or not e or not bl: return None
    b = max(bl, key=lambda x: abs(x["z"]))
    fg = flip(g["alt"], g["ref"], e["a1"], e["a2"])
    fb = flip(b["a1"], b["a2"], e["a1"], e["a2"])
    if fg is None or fb is None: return None
    beta_y = e["eff"]
    if abs(beta_y) < 1e-15 or abs(g["beta"]) < 1e-15: return None
    bq_t = g["beta"] * fg; b_t = beta_y / bq_t
    p = min(max(e["f1"], 1e-4), 1 - 1e-4)
    se_q = 1.0 / math.sqrt(2 * p * (1 - p) * b["n"])
    bq_b = b["z"] * se_q * fb
    if abs(bq_b) < 1e-15: return None
    b_b = beta_y / bq_b
    zy = beta_y / e["se"]; zb = abs(b["z"]); zt = abs(g["beta"] / g["se"])
    if zy == 0 or zb <= 0 or zt <= 0: return None
    varS = (b_b ** 2 + b_t ** 2) / zy ** 2 + b_b ** 2 / zb ** 2 + b_t ** 2 / zt ** 2
    varT = (b_b - b_t) ** 2 / zy ** 2 + b_b ** 2 / zb ** 2 + b_t ** 2 / zt ** 2
    return dict(gene=gene, ensg=ensg, rsid=rsid, fg=fg, fb=fb, g=g, e=e, b=b, nrows=len(bl),
                bq_b=bq_b, bq_t=bq_t, b_b=b_b, b_t=b_t, se_q=se_q, zy=zy, zb=zb, zt=zt,
                z_old=(b_b - b_t) / math.sqrt(varS), z_T=(b_b - b_t) / math.sqrt(varT),
                z_e=(bq_b - bq_t) / math.sqrt(se_q ** 2 + g["se"] ** 2),
                sign_disc=(b_b * b_t < 0))

try:
    part("Part2 端到端 spot-check")
    disc_sorted = sorted([r for r in outc if r["sign_disc"] == "True" and float(r["q_diff"]) < 0.05],
                         key=lambda r: abs(float(r["z_diff"])), reverse=True)
    conc_sig = sorted([r for r in outc if r["sign_disc"] == "False" and float(r["q_diff"]) < 0.05],
                      key=lambda r: abs(float(r["z_diff"])), reverse=True)
    conc_eq = sorted([r for r in outc if r["sign_disc"] == "False"],
                     key=lambda r: abs(float(r["z_diff"])))
    spot = [r["gene"] for r in disc_sorted[:6]] + [r["gene"] for r in conc_sig[:2]] + [r["gene"] for r in conc_eq[:2]]
    for g in ("ABO", "SLC47A1", "RGS14"):
        if g in out_by_gene and g not in spot: spot.append(g)
    spot = spot[:12]
    print("spot genes:", spot, flush=True)

    import pyarrow as pa, pyarrow.compute as pc
    spot_ensg = {out_by_gene[g]["ensg"] for g in spot if g in out_by_gene}
    spot_rsids = {lead[e]["rsid"] for e in spot_ensg if e in lead}
    spot_genes = spot_ensg
    raw = {}
    pf = pq.ParquetFile(CCP)
    cols = ["gene_id", "rsid", "chromosome", "position", "ref", "alt", "variant",
            "beta", "se", "pvalue", "maf", "median_tpm", "type", "r2"]
    cols = [c for c in cols if c in pf.schema_arrow.names]
    for i in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        mask = pc.is_in(t.column("rsid"), value_set=pa.array(sorted(spot_rsids)))
        idx = np.nonzero(mask.to_numpy(zero_copy_only=False))[0]
        if len(idx):
            d = t.take(pa.array(idx)).to_pydict()
            for k in range(len(idx)):
                if d["gene_id"][k] in spot_genes:
                    raw[(d["gene_id"][k], d["rsid"][k])] = {c: d[c][k] for c in cols}
    print("原始 parquet 命中 spot 行数:", len(raw), flush=True)

    sign_mismatch = 0; bbad = 0.0; tbad = 0.0; ncmp = 0
    for gene in spot:
        r = out_by_gene.get(gene)
        if r is None:
            print("-- %s: 不在 step3 输出 --" % gene); continue
        c = calc(gene, r["ensg"], r["rsid"])
        print("\n-- %s  rsid=%s  ensg=%s --" % (gene, r["rsid"], r["ensg"]))
        if c is None:
            print("   calc() 返回 None: lead=%s egfr=%s blood=%s" %
                  (r["ensg"] in lead, r["rsid"] in egfr, (r["ensg"], r["rsid"]) in blood))
            continue
        rw = raw.get((r["ensg"], lead[r["ensg"]]["rsid"])) if r["ensg"] in lead else None
        if rw:
            print("   raw GTEx: chr%s:%s %s/%s var=%s beta=%s se=%s p=%s maf=%s tpm=%s type=%s r2=%s" %
                  (rw.get("chromosome"), rw.get("position"), rw.get("ref"), rw.get("alt"), rw.get("variant"),
                   rw.get("beta"), rw.get("se"), rw.get("pvalue"), rw.get("maf"), rw.get("median_tpm"),
                   rw.get("type"), rw.get("r2")))
        else:
            print("   [警告] 原始 parquet 未找到该基因+rsid 行")
        for br in c["b"] if isinstance(c["b"], list) else [c["b"]]:
            print("   eQTLGen: z=%s a1=%s a2=%s n=%s chr%s:%s fdr=%s  (该键共有 %d 行)" %
                  (br["z"], br["a1"], br["a2"], br["n"], br["ch"], br["pos"], br["fdr"], c["nrows"]))
        print("   eGFR   : a1=%s a2=%s f1=%.4f eff=%.5g se=%.3g p=%.3g chr%s:%s" %
              (c["e"]["a1"], c["e"]["a2"], c["e"]["f1"], c["e"]["eff"], c["e"]["se"], c["e"]["p"], c["e"]["ch"], c["e"]["pos"]))
        print("   flip: fg=%s fb=%s | bq_t=%.5g bq_b=%.5g | b_t=%.5g b_b=%.5g" %
              (c["fg"], c["fb"], c["bq_t"], c["bq_b"], c["b_t"], c["b_b"]))
        print("   zy=%.3f zb=%.1f zt=%.1f | z_old=%.2f z_T=%.2f z_e=%.2f | sign=%s" %
              (c["zy"], c["zb"], c["zt"], c["z_old"], c["z_T"], c["z_e"], c["sign_disc"]))
        print("   step3文件: b_blood=%s b_tissue=%s z_diff=%s sign=%s q=%s" %
              (r["b_blood"], r["b_tissue"], r["z_diff"], r["sign_disc"], r["q_diff"]))
        ncmp += 1
        if c["sign_disc"] != (r["sign_disc"] == "True"): sign_mismatch += 1
        bbad = max(bbad, abs(c["b_b"] - float(r["b_blood"])))
        tbad = max(tbad, abs(c["b_t"] - float(r["b_tissue"])))
    print("\n[spot 一致性] 对比 %d 基因: sign不一致=%d  max|Δb_blood|=%.3g  max|Δb_tissue|=%.3g" %
          (ncmp, sign_mismatch, bbad, tbad), flush=True)

except Exception:
    traceback.print_exc()

try:
    part("Part3 工具变量强度/对齐审计（全量 %d 行）" % len(outc))
    allcalc = []
    for r in outc:
        c = calc(r["gene"], r["ensg"], r["rsid"])
        if c is not None: allcalc.append((r, c))
    n = len(allcalc)
    zb_arr = np.array([c["zb"] for _, c in allcalc])
    sd = np.array([c["sign_disc"] for _, c in allcalc])
    print("n=%d  |z_blood|: median=%.1f  p90=%.1f  max=%.1f" %
          (n, np.median(zb_arr), np.percentile(zb_arr, 90), zb_arr.max()))
    print("  |z|>100: %d   |z|>50: %d   |z|<5.45(=p>5e-8): %d" %
          ((zb_arr > 100).sum(), (zb_arr > 50).sum(), (zb_arr < 5.45).sum()))
    for lab, m in (("discordant", sd), ("concordant", ~sd)):
        if m.sum() == 0: continue
        print("  %s: n=%d  median|z|=%.1f  frac|z|>100=%.3f  frac|z|>50=%.3f  frac|z|<5.45=%.3f" %
              (lab, m.sum(), np.median(zb_arr[m]), (zb_arr[m] > 100).mean(), (zb_arr[m] > 50).mean(), (zb_arr[m] < 5.45).mean()))

    p_old = np.array([2 * (1 - stats.norm.cdf(abs(c["z_old"]))) for _, c in allcalc])
    p_T = np.array([2 * (1 - stats.norm.cdf(abs(c["z_T"]))) for _, c in allcalc])
    p_e = np.array([2 * (1 - stats.norm.cdf(abs(c["z_e"]))) for _, c in allcalc])
    q_old = bh_fdr(p_old); q_T = bh_fdr(p_T); q_e = bh_fdr(p_e)
    print("discordant & FDR<0.05:  原公式=%d   T修正=%d   eQTL尺度=%d" %
          ((sd & (q_old < 0.05)).sum(), (sd & (q_T < 0.05)).sum(), (sd & (q_e < 0.05)).sum()))
    file_cnt = sum(1 for r in outc if r["sign_disc"] == "True" and float(r["q_diff"]) < 0.05)
    print("step3 文件内 discordant&FDR<0.05 = %d" % file_cnt)
    dz = np.array([abs(float(r["z_diff"]) - c["z_old"]) for r, c in allcalc])
    dsign = sum(1 for r, c in allcalc if c["sign_disc"] != (r["sign_disc"] == "True"))
    print("文件z_diff vs 重算z_old: max|Δ|=%.3g  median=%.3g;  sign不一致=%d/%d" %
          (dz.max(), np.median(dz), dsign, n))

    def _int(x):
        try: return int(float(x))
        except Exception: return None
    mism = 0; checked = 0
    for r, c in allcalc:
        if _int(c["b"]["ch"]) is not None and _int(c["e"]["ch"]) is not None:
            checked += 1
            if _int(c["b"]["ch"]) != _int(c["e"]["ch"]) or _int(c["b"]["pos"]) != _int(c["e"]["pos"]):
                mism += 1
    print("eQTLGen(chr,pos) vs eGFR(chr,pos) 不一致: %d / %d  (均为 b37, 应完全一致)" % (mism, checked))

    pal_all = 0; pal_disc = 0; tot = 0; tot_d = 0
    for r, c in allcalc:
        s_ = {c["g"]["ref"], c["g"]["alt"]}
        ispal = s_ == {"A", "T"} or s_ == {"C", "G"}
        tot += 1
        if ispal: pal_all += 1
        if c["sign_disc"]:
            tot_d += 1
            if ispal: pal_disc += 1
    print("回文SNP(A/T或C/G): 全部 %d/%d (%.1f%%)  错位组 %d/%d (%.1f%%)" %
          (pal_all, tot, 100.0 * pal_all / max(tot, 1), pal_disc, tot_d, 100.0 * pal_disc / max(tot_d, 1)))

    topz = sorted(allcalc, key=lambda t: -t[1]["zb"])[:5]
    print("|z_blood| 最大的 5 个输出行: " + "; ".join("%s(z=%.0f)" % (c["gene"], c["zb"]) for _, c in topz))

except Exception:
    traceback.print_exc()

try:
    part("Part4 跨器官 overlap 重算")
    kid = {}
    for r in tsv_rows(S1):
        if not r["b_kidney"]: continue
        kid[r["gene"]] = (float(r["b_blood"]) * float(r["b_kidney"]) < 0)
    col = {r["gene"]: (r["sign_disc"] == "True") for r in outc}
    eso = {r["gene"]: (r["sign_disc"] == "True") for r in oute}
    cole_q = {r["gene"]: float(r["q_diff"]) for r in outc}
    eseo_q = {r["gene"]: float(r["q_diff"]) for r in oute}

    def ov(a, b, label):
        common = sorted(set(a) & set(b)); N = len(common)
        da = {g for g in common if a[g]}; db = {g for g in common if b[g]}
        K = len(da); nn = len(db); k = len(da & db)
        exp = nn * K / N if N else 0
        p = stats.hypergeom.sf(k - 1, N, K, nn) if (N and K and nn and k) else float("nan")
        print("%-34s common=%d  A_disc=%d  B_disc=%d  both=%d  exp=%.1f  p=%.3g" %
              (label, N, K, nn, k, exp, p))
        return da & db

    both_kc = ov(kid, col, "肾v8 x 结肠v10")
    both_ce = ov(col, eso, "结肠v10 x 食管v10")
    both_ke = ov(kid, eso, "肾v8 x 食管v10")
    tri = set(kid) & set(col) & set(eso)
    tri_d = [g for g in tri if kid[g] and col[g] and eso[g]]
    print("三器官共同错位: %d" % len(tri_d))
    ce_sig = ov({g: (col[g] and cole_q[g] < 0.05) for g in col},
                {g: (eso[g] and eseo_q[g] < 0.05) for g in eso},
                "结肠 x 食管 (sign & FDR<0.05)")

    col_ensg = {r["gene"]: r["ensg"] for r in outc}
    eso_ensg = {r["gene"]: r["ensg"] for r in oute}

    def same_lead_snp(g):
        ce = col_ensg.get(g); ee = eso_ensg.get(g)
        if not ce or not ee or ce not in lead or ee not in leade: return False
        return lead[ce]["rsid"] == leade[ee]["rsid"]

    common_ce = set(col) & set(eso)
    shared = [g for g in common_ce if same_lead_snp(g)]
    shared_both = [g for g in both_ce if same_lead_snp(g)]
    print("结肠-食管共同基因=%d  其中 lead rsid 相同=%d; 双错位基因中 lead rsid 相同=%d/%d" %
          (len(common_ce), len(shared), len(shared_both), len(both_ce)))

    print("\n结肠x食管 双错位 (按 max(q) 升序 top30):")
    for g in sorted(both_ce, key=lambda g: max(cole_q[g], eseo_q[g]))[:30]:
        tag = "same_snp" if g in shared_both else ""
        print("   %-14s colon_q=%.2g  eso_q=%.2g  %s" % (g, cole_q[g], eseo_q[g], tag))
    print("\n肾v8x结肠v10 双错位 %d 个: %s" % (len(both_kc), sorted(both_kc)))
    print("ABO: kidney=%s colon=%s eso=%s" % (kid.get("ABO"), col.get("ABO"), eso.get("ABO")))

except Exception:
    traceback.print_exc()

print("\n[done] 总耗时 %.1f min" % ((time.time() - T0) / 60), flush=True)

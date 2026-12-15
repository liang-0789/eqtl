# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import gzip, os, math, sys, json
from collections import defaultdict
from pyliftover import LiftOver
from scipy import stats

from _paths import DKD, require        # noqa: E402  (跨项目 DKD 数据目录, A11)

sys.stdout.reconfigure(encoding="utf-8")

OUT  = _paths.RES
EQTLGEN = os.path.join(DKD, "coloc", "eqtlgen_cis_significant.txt.gz")
GTEX    = os.path.join(DKD, "renal_eqtl", "Kidney_Cortex.allpairs.txt.gz")
EGFR    = os.path.join(DKD, "coloc", "stanzick_egfr.txt.gz")
CHAIN   = os.path.join(DKD, "renal_eqtl", "b37ToHg38.over.chain")

GTEX_N = 73
Z_MAX  = 100.0
MAX_GENES = int(sys.argv[1]) if len(sys.argv) > 1 else 0

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def comp(s): return "".join(COMP.get(c, c) for c in s)

def read_eqtlgen(path):
    lead, nrow = {}, 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        i_p, i_snp, i_ch, i_pos = ix["Pvalue"], ix["SNP"], ix["SNPChr"], ix["SNPPos"]
        i_a1, i_a2, i_z = ix["AssessedAllele"], ix["OtherAllele"], ix["Zscore"]
        i_g, i_gs, i_n = ix["Gene"], ix["GeneSymbol"], ix["NrSamples"]
        for line in f:
            nrow += 1
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= i_n: continue
            try:
                z = float(fl[i_z]); p = float(fl[i_p])
            except Exception:
                continue
            if not math.isfinite(z) or abs(z) > Z_MAX: continue
            sym = fl[i_gs]
            if not sym: continue
            cur = lead.get(sym)
            if cur is None or abs(z) > abs(cur["z"]):
                try:
                    lead[sym] = dict(snp=fl[i_snp], chr=int(fl[i_ch]), pos=int(fl[i_pos]),
                                     a1=fl[i_a1].upper(), a2=fl[i_a2].upper(),
                                     z=z, p=p, ensg=fl[i_g].split(".")[0], n=int(fl[i_n]))
                except Exception:
                    continue
    print(f"[eQTLGen] rows={nrow:,}  genes_with_lead={len(lead):,}")
    return lead

def read_egfr(path, keys):
    out, nrow = {}, 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        i_ch, i_pos = ix["chr"], ix["pos"]
        i_a1, i_a2, i_f1 = ix["Allele1"], ix["Allele2"], ix["Freq1"]
        i_eff, i_se, i_pv = ix["Effect"], ix["StdErr"], ix["P.value"]
        for line in f:
            nrow += 1
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= i_pv: continue
            try:
                k = (int(fl[i_ch]), int(fl[i_pos]))
            except Exception:
                continue
            if k not in keys: continue
            try:
                out[k] = dict(a1=fl[i_a1].upper(), a2=fl[i_a2].upper(), f1=float(fl[i_f1]),
                              eff=float(fl[i_eff]), se=float(fl[i_se]), p=float(fl[i_pv]))
            except Exception:
                continue
    print(f"[eGFR] rows={nrow:,}  matched_leads={len(out):,}")
    return out

def to_b38(keys):
    lo = LiftOver(CHAIN)
    m = {}
    for (ch, po) in keys:
        try:
            r = lo.convert_coordinate(str(ch), po)
        except Exception:
            r = None
        if r:
            tgt = str(r[0][0]).replace("chr", "")
            if not tgt.isdigit():
                continue
            m[(ch, po)] = (int(tgt), int(r[0][1]))
    print(f"[liftover] {len(m):,}/{len(keys):,} mapped")
    return m

def read_gtex(path, target):
    out, nrow = {}, 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            nrow += 1
            fl = line.rstrip("\n").split("\t")
            if len(fl) < 9: continue
            gid = fl[0].split(".")[0]
            tgt = target.get(gid)
            if not tgt: continue
            parts = fl[1].split("_")
            if len(parts) < 5: continue
            try:
                ch = int(parts[0].replace("chr", "")); po = int(parts[1])
            except Exception:
                continue
            if (ch, po) not in tgt: continue
            try:
                out[(gid, ch, po)] = dict(ref=parts[2].upper(), alt=parts[3].upper(),
                                          maf=float(fl[5]), pval=float(fl[6]),
                                          slope=float(fl[7]), se=float(fl[8]))
            except Exception:
                continue
    print(f"[GTEx] rows={nrow:,}  matched={len(out):,}")
    return out

def align(a1, a2, r_a1, r_a2):
    
    if r_a1 == a1: return 1.0
    if r_a1 == a2: return -1.0
    if r_a1 == comp(a1): return -1.0
    if r_a1 == comp(a2): return 1.0
    return None

def wald_blood(lead_rec, e):
    
    f = align(lead_rec["a1"], lead_rec["a2"], e["a1"], e["a2"])
    if f is None: return None
    beta_y = e["eff"] * f
    if abs(beta_y) < 1e-15: return None
    p = min(max(e["f1"], 1e-4), 1 - 1e-4)
    se_q = 1.0 / math.sqrt(2 * p * (1 - p) * lead_rec["n"])
    beta_q = lead_rec["z"] * se_q
    if abs(beta_q) < 1e-15:
        return None
    b = beta_y / beta_q
    z_b = b / (abs(b) * math.sqrt(1 / (beta_y / e["se"]) ** 2 + 1 / lead_rec["z"] ** 2))
    return dict(b=b, z=z_b, p=2 * (1 - stats.norm.cdf(abs(z_b))))

def wald_kidney(g, e):
    
    f = align(g["alt"], g["ref"], e["a1"], e["a2"])
    if f is None: return None
    beta_y = e["eff"] * f
    if abs(beta_y) < 1e-15: return None
    beta_q = g["slope"]
    if abs(beta_q) < 1e-15: return None
    b = beta_y / beta_q
    z_b = b / (abs(b) * math.sqrt(1 / (beta_y / e["se"]) ** 2 + 1 / (g["slope"] / g["se"]) ** 2))
    return dict(b=b, z=z_b, p=2 * (1 - stats.norm.cdf(abs(z_b))))

def main():
    require(EQTLGEN, "eQTLGen 原始文件")
    require(EGFR, "eGFR 原始文件")
    require(GTEX, "GTEx kidney eQTL 文件")
    require(CHAIN, "b37->hg38 chain 文件")
    lead = read_eqtlgen(EQTLGEN)
    if MAX_GENES:
        lead = dict(sorted(lead.items(), key=lambda kv: -abs(kv[1]["z"]))[:MAX_GENES])
        print(f"[limit] genes kept = {len(lead)}")
    keys = {(r["chr"], r["pos"]) for r in lead.values()}
    egfr = read_egfr(EGFR, keys)
    b38 = to_b38(keys)
    target = defaultdict(set)
    for sym, r in lead.items():
        k = (r["chr"], r["pos"])
        if k in b38:
            target[r["ensg"]].add(b38[k])
    gtex = read_gtex(GTEX, target)

    rows = []
    for sym, r in sorted(lead.items()):
        k = (r["chr"], r["pos"])
        e = egfr.get(k)
        if e is None: continue
        bw = wald_blood(r, e)
        if bw is None: continue
        k38 = b38.get(k)
        g = gtex.get((r["ensg"], *k38)) if k38 else None
        kw = wald_kidney(g, e) if g else None
        rows.append(dict(gene=sym, ensg=r["ensg"], snp=r["snp"], chr=r["chr"], pos37=r["pos"],
                         n_blood=r["n"], z_blood=round(r["z"], 2),
                         b_blood=bw["b"], p_blood=bw["p"], z_b_blood=bw["z"],
                         in_gtex=(g is not None),
                         b_kidney=(kw["b"] if kw else None),
                         p_kidney=(kw["p"] if kw else None),
                         z_b_kidney=(kw["z"] if kw else None)))

    shadow = [r for r in rows if r["b_kidney"] is not None]
    disc = [r for r in shadow if r["b_blood"] * r["b_kidney"] < 0]
    strong = [r for r in disc if r["p_blood"] < 0.05 and r["p_kidney"] < 0.05]

    os.makedirs(OUT, exist_ok=True)
    po = os.path.join(OUT, "step1_blood_vs_kidney.tsv")
    cols = ["gene","ensg","snp","chr","pos37","n_blood","z_blood","b_blood","p_blood","z_b_blood",
            "in_gtex","b_kidney","p_kidney","z_b_kidney"]
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join("" if r[c] is None else (f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]))
                               for c in cols) + "\n")

    print("\n===== Step1 summary =====")
    print(f"genes total (blood MR ok)     : {len(rows):,}")
    print(f"  also in GTEx (paired)       : {len(shadow):,}")
    print(f"  sign-discordant             : {len(disc):,}  ({100*len(disc)/max(len(shadow),1):.1f}%)")
    print(f"  strong discordant (both p<.05): {len(strong):,}")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

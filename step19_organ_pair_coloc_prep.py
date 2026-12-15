# -*- coding: utf-8 -*-

import os
import sys
import time
import random
import argparse

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc

sys.stdout.reconfigure(encoding="utf-8")

COLS = ["gene_id", "chromosome", "position", "ref", "alt", "rsid",
        "maf", "beta", "se", "an"]
HEADER = ("snp\tgene\tensg\ttissue\tchrom\tpos\tref\talt\trsid\t"
          "maf_t\tbeta_t\tse_t\tN_t\tmaf_b\tbeta_b\tse_b\tN_b\tsign_disc\n")
ALLELE_CODE = {"A": 1, "C": 2, "G": 3, "T": 4}


def read_leads(path):
    
    d = pd.read_csv(path, sep="\t", usecols=["gene_id", "rsid"],
                    encoding="utf-8-sig", dtype=str)
    return dict(zip(d["gene_id"], d["rsid"].fillna("")))


def pick_targets(leads_a, leads_b, max_genes, seed):
    shared = sorted(set(leads_a) & set(leads_b))
    same, diff = [], []
    for g in shared:
        ra, rb = leads_a[g], leads_b[g]
        if ra and rb and ra == rb:
            same.append(g)
        else:
            diff.append(g)
    if max_genes and len(shared) > max_genes:
        rng = random.Random(seed)
        frac = max_genes / len(shared)
        n_same = min(len(same), max(1, int(round(len(same) * frac))))
        n_diff = min(len(diff), max(1, max_genes - n_same))
        same_s = rng.sample(same, n_same)
        diff_s = rng.sample(diff, n_diff)
        target = set(same_s) | set(diff_s)
        print(f"  [sample] shared={len(shared)} -> picked same_lead={len(same_s)}"
              f" diff_lead={len(diff_s)} (max_genes={max_genes})", flush=True)
    else:
        target = set(shared)
        print(f"  [sample] shared={len(shared)} (no cap)", flush=True)
    return target, {g: (leads_a[g], leads_b[g], bool(leads_a[g] and leads_a[g] == leads_b[g]))
                    for g in target}


def scan_holder(path, target):
    
    pf = pq.ParquetFile(path)
    cols = [c for c in COLS if c in pf.schema_arrow.names]
    vs = pa.array(sorted(target))
    parts = {}
    chrom_map = {}
    t0 = time.time()
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        if t.num_rows == 0:
            continue
        t = t.filter(pc.is_in(t.column("gene_id"), value_set=vs))
        if t.num_rows == 0:
            continue
        df = t.to_pandas()
        gcol = df["gene_id"].to_numpy()
        chcol = df["chromosome"].astype(str).to_numpy()
        pos = df["position"].to_numpy(dtype=np.int64)
        refc = np.array([ALLELE_CODE.get(str(x).upper(), 0) for x in df["ref"]], dtype=np.uint8)
        altc = np.array([ALLELE_CODE.get(str(x).upper(), 0) for x in df["alt"]], dtype=np.uint8)
        beta = df["beta"].to_numpy(dtype=np.float32)
        se = df["se"].to_numpy(dtype=np.float32)
        maf = df["maf"].to_numpy(dtype=np.float32)
        an = df["an"].to_numpy(dtype=np.float32)
        for g, idx in pd.Series(np.arange(len(gcol)), index=gcol).groupby(level=0).indices.items():
            chrom = chcol[idx[0]]
            code = chrom_map.setdefault(chrom, len(chrom_map) + 1)
            slot = parts.get(g)
            if slot is None:
                slot = ([], [], [], [], [], [], [], code)
                parts[g] = slot
            slot[0].append(pos[idx])
            slot[1].append(refc[idx])
            slot[2].append(altc[idx])
            slot[3].append(beta[idx])
            slot[4].append(se[idx])
            slot[5].append(maf[idx])
            slot[6].append(an[idx])
    acc = {}
    for g, slot in parts.items():
        pos = np.concatenate(slot[0])
        order = np.argsort(pos, kind="stable")
        pos = pos[order]
        keep = np.ones(len(pos), dtype=bool)
        keep[:-1] = pos[:-1] != pos[1:]
        acc[g] = (slot[7], pos[keep],
                  np.concatenate(slot[1])[order][keep],
                  np.concatenate(slot[2])[order][keep],
                  np.concatenate(slot[3])[order][keep],
                  np.concatenate(slot[4])[order][keep],
                  np.concatenate(slot[5])[order][keep],
                  np.concatenate(slot[6])[order][keep])
    n = sum(len(v[1]) for v in acc.values())
    print(f"  [hold] {os.path.basename(path)}: genes={len(acc)} variants={n:,} "
          f"({time.time()-t0:.0f}s)", flush=True)
    return acc, chrom_map


def stream_join(path, holder, chrom_map, organ_a, organ_b, out_path, nsnp_min=50):
    pf = pq.ParquetFile(path)
    cols = [c for c in COLS if c in pf.schema_arrow.names]
    vs = pa.array(sorted(holder.keys()))
    n_pair = 0
    cnt = {}
    tissue = f"{organ_a}|{organ_b}"
    t0 = time.time()
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(HEADER)
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=cols)
            if t.num_rows == 0:
                continue
            t = t.filter(pc.is_in(t.column("gene_id"), value_set=vs))
            if t.num_rows == 0:
                continue
            df = t.to_pandas()
            gcol = df["gene_id"].to_numpy()
            chcol = df["chromosome"].astype(str).to_numpy()
            pos = df["position"].to_numpy(dtype=np.int64)
            ref = df["ref"].astype(str).str.upper().to_numpy()
            alt = df["alt"].astype(str).str.upper().to_numpy()
            rsid = df["rsid"].astype(str).to_numpy()
            beta = df["beta"].to_numpy(dtype=float)
            se = df["se"].to_numpy(dtype=float)
            maf = df["maf"].to_numpy(dtype=float)
            an = df["an"].to_numpy(dtype=float)
            for g, idx in pd.Series(np.arange(len(gcol)), index=gcol).groupby(level=0).indices.items():
                h = holder.get(g)
                if h is None:
                    continue
                a_chrom, a_pos, a_rc, a_ac, a_beta, a_se, a_maf, a_an = h
                if chrom_map.get(chcol[idx[0]]) != a_chrom:
                    continue
                bpos = pos[idx]
                j = np.searchsorted(a_pos, bpos)
                jj = np.clip(j, 0, len(a_pos) - 1)
                ok = a_pos[jj] == bpos
                if not ok.any():
                    continue
                sel = idx[ok]
                jj = jj[ok]
                lines = []
                for k, a_i in zip(sel, jj):
                    br, ba = ref[k], alt[k]
                    ar = {1: "A", 2: "C", 3: "G", 4: "T"}.get(int(a_rc[a_i]), "N")
                    aa = {1: "A", 2: "C", 3: "G", 4: "T"}.get(int(a_ac[a_i]), "N")
                    if ar == br and aa == ba:
                        sgn = 1.0
                    elif ar == ba and aa == br:
                        sgn = -1.0
                    else:
                        continue
                    n_pair += 1
                    nt = (float(a_an[a_i]) / 2.0) if a_an[a_i] else float("nan")
                    nb = (an[k] / 2.0) if an[k] else float("nan")
                    snp = f"{a_chrom}_{int(a_pos[a_i])}_{ar}_{aa}"
                    lines.append(f"{snp}\t{g}\t{g}\t{tissue}\t{a_chrom}\t{int(a_pos[a_i])}\t"
                                 f"{ar}\t{aa}\t{rsid[k]}\t"
                                 f"{float(a_maf[a_i]):.6g}\t{float(a_beta[a_i]):.6g}\t"
                                 f"{float(a_se[a_i]):.6g}\t{nt:.6g}\t"
                                 f"{maf[k]:.6g}\t{beta[k]*sgn:.6g}\t{se[k]:.6g}\t{nb:.6g}\tNA\n")
                if lines:
                    cnt[g] = cnt.get(g, 0) + len(lines)
                    f.write("".join(lines))
    n_gene = sum(1 for v in cnt.values() if v >= nsnp_min)
    print(f"  [join] {os.path.basename(path)}: paired_variants={n_pair:,} "
          f"genes_with_ >= {nsnp_min} snps={n_gene}/{len(cnt)} "
          f"({time.time()-t0:.0f}s)", flush=True)
    return n_pair


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organ-a", required=True)
    ap.add_argument("--parquet-a", required=True)
    ap.add_argument("--leads-a", required=True)
    ap.add_argument("--organ-b", required=True)
    ap.add_argument("--parquet-b", required=True)
    ap.add_argument("--leads-b", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stratum-out", required=True)
    ap.add_argument("--max-genes", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.stratum_out, exist_ok=True)
    tag = f"{a.organ_a}_vs_{a.organ_b}"
    print(f"[prep] {tag}", flush=True)

    leads_a = read_leads(a.leads_a)
    leads_b = read_leads(a.leads_b)
    target, stratum = pick_targets(leads_a, leads_b, a.max_genes, a.seed)

    sp = os.path.join(a.stratum_out, f"{tag}_stratum.tsv")
    n_same = sum(1 for v in stratum.values() if v[2])
    with open(sp, "w", encoding="utf-8") as f:
        f.write("gene\trsid_a\trsid_b\tsame_lead\n")
        for g in sorted(stratum):
            ra, rb, same = stratum[g]
            f.write(f"{g}\t{ra}\t{rb}\t{same}\n")
    print(f"  [stratum] same_lead={n_same}/{len(stratum)} -> {sp}", flush=True)

    holder, chrom_map = scan_holder(a.parquet_a, target)
    out = os.path.join(a.out, f"{tag}_coloc_input.tsv")
    n_pair = stream_join(a.parquet_b, holder, chrom_map,
                         a.organ_a, a.organ_b, out)
    print(f"[saved] {out}  paired_variants={n_pair:,}", flush=True)


if __name__ == "__main__":
    main()
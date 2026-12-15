# -*- coding: utf-8 -*-

import os
import sys
import time

import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc

sys.stdout.reconfigure(encoding="utf-8")

NEED_COLS = ["molecular_trait_id", "gene_id", "chromosome", "position", "ref", "alt",
             "variant", "rsid", "maf", "beta", "se", "an", "pvalue"]


def fmt(v):
    
    if v is None:
        return "."
    try:
        f = float(v)
    except (TypeError, ValueError):
        return "."
    if f != f:
        return "."
    return f"{f:.6g}"


def scan_trait_aggregate(path, label):
    
    pf = pq.ParquetFile(path)
    cols = [c for c in NEED_COLS if c in pf.schema_arrow.names]
    missing = [c for c in ["gene_id", "molecular_trait_id", "pvalue"] if c not in cols]
    if missing:
        raise SystemExit(f"[错误] {path} 缺少必需列: {missing}")

    trait_agg = {}
    t0 = time.time()
    top_cols = ["chromosome", "position", "ref", "alt", "beta", "se", "maf", "pvalue"]
    keys = ["gene_id", "molecular_trait_id"]

    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        if t.num_rows == 0:
            continue
        df = t.to_pandas()
        if "pvalue" in df.columns:
            df = df[df["pvalue"].notna()]
        if df.empty:
            continue

        gb = df.groupby(keys, sort=True)
        n_per = gb.size()
        idx = gb["pvalue"].idxmin()
        top = df.loc[idx.values, top_cols]

        nv = n_per.to_numpy()
        gk = n_per.index.to_frame(index=False)
        genes = gk["gene_id"].to_numpy()
        traits = gk["molecular_trait_id"].to_numpy()
        arr = {c: top[c].to_numpy() for c in top_cols}

        for j in range(len(nv)):
            key = (genes[j], traits[j])
            cur = trait_agg.get(key)
            nj = int(nv[j])
            pj = arr["pvalue"][j]
            if cur is None:
                trait_agg[key] = [nj, pj, arr["chromosome"][j], int(arr["position"][j]),
                                  arr["ref"][j], arr["alt"][j], arr["beta"][j],
                                  arr["se"][j], arr["maf"][j]]
            else:
                cur[0] += nj
                if pj < cur[1]:
                    cur[1] = pj
                    cur[2] = arr["chromosome"][j]
                    cur[3] = int(arr["position"][j])
                    cur[4] = arr["ref"][j]
                    cur[5] = arr["alt"][j]
                    cur[6] = arr["beta"][j]
                    cur[7] = arr["se"][j]
                    cur[8] = arr["maf"][j]

    best = {}
    for (g, tr), v in trait_agg.items():
        cur = best.get(g)
        if cur is None or v[1] < cur[2]:
            best[g] = (tr, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8])

    print(f"  [{label}] traits={len(trait_agg):,}  genes={len(best):,}  "
          f"({time.time()-t0:.0f}s)", flush=True)
    return best


def scan_positions(path, want_genes, want_positions, label):
    
    pf = pq.ParquetFile(path)
    cols = [c for c in ["gene_id", "molecular_trait_id", "chromosome", "position",
                        "ref", "alt", "beta", "se", "pvalue"] if c in pf.schema_arrow.names]
    vs_g = pa.array(sorted(want_genes), type=pf.schema_arrow.field("gene_id").type)
    vs_p = pa.array(sorted(want_positions), type=pf.schema_arrow.field("position").type)
    hit = {}
    t0 = time.time()
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        if t.num_rows == 0:
            continue
        t = t.filter(pc.is_in(t.column("position"), value_set=vs_p))
        if t.num_rows == 0:
            continue
        t = t.filter(pc.is_in(t.column("gene_id"), value_set=vs_g))
        if t.num_rows == 0:
            continue
        d = t.to_pydict()
        gs, ps = d["gene_id"], d["position"]
        rf, al, be, se, pv = d["ref"], d["alt"], d["beta"], d["se"], d["pvalue"]
        mt = d["molecular_trait_id"]
        for j in range(t.num_rows):
            key = (gs[j], ps[j])
            cur = hit.get(key)
            pj = pv[j] if pv[j] is not None else float("inf")
            if cur is None or pj < cur[4]:
                hit[key] = (rf[j], al[j], be[j], se[j], pj, mt[j])
    print(f"  [{label} @lc-top-positions] matched_variant_gene_pairs={len(hit):,}  "
          f"({time.time()-t0:.0f}s)", flush=True)
    return hit


def allele_relation(r1, a1, r2, a2):
    
    if r1 == r2 and a1 == a2:
        return "same"
    if r1 == a2 and a1 == r2:
        return "swapped"
    return "mismatch"


def main():
    if len(sys.argv) < 5:
        raise SystemExit("用法: python step20_leafcutter_vs_majiq.py "
                         "<leafcutter.parquet> <majiq.parquet> <organ> <out_dir>")
    lc_path, mj_path, organ, out_dir = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    os.makedirs(out_dir, exist_ok=True)

    t_start = time.time()
    print(f"[step20] organ={organ}", flush=True)
    print(f"  leafcutter = {lc_path}", flush=True)
    print(f"  majiq      = {mj_path}", flush=True)

    print("[pass1] 逐基因挑选最佳性状 + top 变异 ...", flush=True)
    lc = scan_trait_aggregate(lc_path, "leafcutter")
    mj = scan_trait_aggregate(mj_path, "majiq")

    lc_genes = set(lc)
    mj_genes = set(mj)
    shared = sorted(lc_genes & mj_genes)
    print(f"  genes: leafcutter={len(lc_genes):,}  majiq={len(mj_genes):,}  "
          f"shared={len(shared):,}", flush=True)

    lc_top_pos = {lc[g][4] for g in shared}
    print("[pass2] 在 majiq 中检索 leafcutter top 位点 ...", flush=True)
    mj_at = scan_positions(mj_path, set(shared), lc_top_pos, "majiq")

    detail_path = os.path.join(out_dir, f"leafcutter_vs_majiq_{organ}.tsv")
    cols_out = [
        "gene_id",
        "lc_best_trait", "lc_n_variants",
        "lc_top_variant", "lc_top_chrom", "lc_top_pos", "lc_top_ref", "lc_top_alt",
        "lc_top_pvalue", "lc_top_beta", "lc_top_se", "lc_top_maf",
        "mj_best_trait", "mj_n_variants",
        "mj_top_variant", "mj_top_chrom", "mj_top_pos", "mj_top_ref", "mj_top_alt",
        "mj_top_pvalue", "mj_top_beta", "mj_top_se", "mj_top_maf",
        "same_top_position", "allele_status", "same_top_variant", "allele_mismatch",
        "mj_beta_at_lc_top_harmonized", "mj_pvalue_at_lc_top",
        "sign_comparable", "sign_concordant", "null_same_variant_prob",
    ]

    n_same_pos = 0
    n_same_top = 0
    n_allele_mismatch = 0
    n_found_at_lc_top = 0
    n_sign_cmp = 0
    n_sign_con = 0
    null_probs = []

    with open(detail_path, "w", encoding="utf-8") as f:
        f.write("\t".join(cols_out) + "\n")
        for g in shared:
            ltr, ln, lp, lch, lpo, lrf, lal, lbe, lse, lmf = lc[g]
            mtr, mn, mp, mch, mpo, mrf, mal, mbe, mse, mmf = mj[g]

            lc_var = f"{lch}:{lpo}:{lrf}:{lal}"
            mj_var = f"{mch}:{mpo}:{mrf}:{mal}"

            same_pos = (lch == mch and lpo == mpo)
            if same_pos:
                rel = allele_relation(lrf, lal, mrf, mal)
            else:
                rel = "na"
            same_top_variant = bool(same_pos and rel in ("same", "swapped"))
            allele_mismatch = bool(same_pos and rel == "mismatch")
            if same_pos:
                n_same_pos += 1
            if same_top_variant:
                n_same_top += 1
            if allele_mismatch:
                n_allele_mismatch += 1

            rec = mj_at.get((g, lpo))
            mj_h_beta = None
            mj_h_p = None
            sign_cmp = False
            sign_con = ""
            if rec is not None:
                n_found_at_lc_top += 1
                rrf, ral, rbe, rse, rpv, _rtr = rec
                r = allele_relation(lrf, lal, rrf, ral)
                if r == "same":
                    mj_h_beta, mj_h_p = rbe, rpv
                elif r == "swapped":
                    mj_h_beta = (-rbe) if rbe is not None else None
                    mj_h_p = rpv
                if mj_h_beta is not None and lbe is not None:
                    sign_cmp = True
                    n_sign_cmp += 1
                    sc = (lbe > 0) == (mj_h_beta > 0)
                    sign_con = sc
                    if sc:
                        n_sign_con += 1

            nl, nm = ln, mn
            null_p = 1.0 / min(nl, nm) if min(nl, nm) > 0 else float("nan")
            null_probs.append(null_p)

            row = [
                g,
                ltr, str(ln),
                lc_var, lch, str(lpo), lrf, lal,
                fmt(lp), fmt(lbe), fmt(lse), fmt(lmf),
                mtr, str(mn),
                mj_var, mch, str(mpo), mrf, mal,
                fmt(mp), fmt(mbe), fmt(mse), fmt(mmf),
                str(same_top_variant), rel, str(same_top_variant), str(allele_mismatch),
                fmt(mj_h_beta), fmt(mj_h_p),
                str(sign_cmp), (str(sign_con) if sign_con != "" else ""), f"{null_p:.6g}",
            ]
            f.write("\t".join(row) + "\n")

    n_shared = len(shared)
    rate_same_top = n_same_top / n_shared if n_shared else float("nan")
    rate_sign = n_sign_con / n_sign_cmp if n_sign_cmp else float("nan")

    valid_nulls = [p for p in null_probs if p == p]
    mean_null = sum(valid_nulls) / len(valid_nulls) if valid_nulls else float("nan")
    srt = sorted(valid_nulls)
    med_null = (srt[len(srt) // 2] if len(srt) % 2
                else (srt[len(srt) // 2 - 1] + srt[len(srt) // 2]) / 2) if srt else float("nan")
    ratio = rate_same_top / mean_null if (mean_null == mean_null and mean_null > 0) else float("nan")

    summary_path = os.path.join(out_dir, f"leafcutter_vs_majiq_{organ}_summary.tsv")
    with open(summary_path, "w", encoding="utf-8") as f:
        f.write("metric\tnumerator\tdenominator\trate\tnote\n")

        def w(metric, num, den, rate, note):
            f.write(f"{metric}\t{num}\t{den}\t{rate}\t{note}\n")

        w("leafcutter_genes", len(lc_genes), 1, len(lc_genes), "leafcutter 文件内有最佳性状的基因数")
        w("majiq_genes", len(mj_genes), 1, len(mj_genes), "majiq 文件内有最佳性状的基因数")
        w("shared_genes", n_shared, 1, n_shared, "两文件共有的基因数(比较分母)")
        w("shared_genes_lc_top_found_in_majiq", n_found_at_lc_top, n_shared,
          f"{n_found_at_lc_top/n_shared:.6g}" if n_shared else ".",
          "leafcutter top 变异位点在 majiq 中有记录(任意 trait)的基因数")
        w("same_top_position", n_same_pos, n_shared,
          f"{n_same_pos/n_shared:.6g}" if n_shared else ".",
          "两方法 top 变异 chrom+pos 相同的基因数/共有基因")
        w("same_top_variant", n_same_top, n_shared, f"{rate_same_top:.6g}",
          "两方法 top 变异为同一位点且等位一致(相同或互换)/共有基因")
        w("allele_mismatch", n_allele_mismatch, n_shared,
          f"{n_allele_mismatch/n_shared:.6g}" if n_shared else ".",
          "同 pos 但 ref/alt 既不相同也不互换(不可比)的基因数")
        w("sign_comparable", n_sign_cmp, n_shared,
          f"{n_sign_cmp/n_shared:.6g}" if n_shared else ".",
          "可在 leafcutter top 位点比较 beta 符号的基因数(分子) / 共有基因(分母)")
        w("sign_concordant", n_sign_con, n_sign_cmp, f"{rate_sign:.6g}",
          "beta 符号一致的基因数(分子) / 可比较基因数(分母)")
        w("mean_null_same_variant_prob", "", "", f"{mean_null:.6g}",
          "随机命中参考值均值 = mean(1/min(n_variants_lc, n_variants_mj))")
        w("median_null_same_variant_prob", "", "", f"{med_null:.6g}",
          "随机命中参考值中位数")
        w("observed_vs_random_ratio", "", "", f"{ratio:.6g}",
          "same_top_variant 观测率 / mean_null_same_variant_prob")

    dt = time.time() - t_start
    print("\n===== 关键结果 =====", flush=True)
    print(f"leafcutter genes = {len(lc_genes):,}", flush=True)
    print(f"majiq genes      = {len(mj_genes):,}", flush=True)
    print(f"shared genes     = {n_shared:,}", flush=True)
    print(f"same_top_position      = {n_same_pos}/{n_shared}", flush=True)
    print(f"same_top_variant       = {n_same_top}/{n_shared} = {rate_same_top:.4f}", flush=True)
    print(f"allele_mismatch        = {n_allele_mismatch}/{n_shared}", flush=True)
    print(f"lc_top found in majiq  = {n_found_at_lc_top}/{n_shared}", flush=True)
    print(f"sign_comparable        = {n_sign_cmp}/{n_shared}", flush=True)
    print(f"sign_concordant        = {n_sign_con}/{n_sign_cmp} = {rate_sign:.4f}", flush=True)
    print(f"null_same_variant_prob = mean {mean_null:.3e}  median {med_null:.3e}", flush=True)
    print(f"observed/random ratio  = {ratio:.1f}x", flush=True)
    print(f"耗时 {dt:.0f}s", flush=True)
    print(f"[saved] {detail_path}", flush=True)
    print(f"[saved] {summary_path}", flush=True)


if __name__ == "__main__":
    main()
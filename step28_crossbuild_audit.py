# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import gzip
import bisect
from collections import defaultdict, Counter

from _paths import REF, DKD, require   # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
EQTLGEN = os.path.join(DKD, "coloc", "eqtlgen_cis_significant.txt.gz")
CHAIN = os.path.join(REF, "hg38ToHg19.over.chain.gz")
ORGANS = ["kidney", "colon", "esophagus", "atrium", "blood"]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def comp(s):
    return "".join(COMP.get(c, "N") for c in s)

def load_chain(path):
    
    blocks = defaultdict(list)
    with gzip.open(path, "rt") as f:
        while True:
            line = f.readline()
            if not line:
                break
            if not line.startswith("chain"):
                continue
            p = line.split()
            t_name, q_strand = p[2], p[9]
            t, q, q_size = int(p[5]), int(p[10]), int(p[8])
            while True:
                l = f.readline()
                if not l or not l.strip():
                    break
                fl = l.split()
                size = int(fl[0])
                dt = int(fl[1]) if len(fl) > 2 else 0
                dq = int(fl[2]) if len(fl) > 2 else 0
                blocks[t_name].append((t, t + size, q, q_size, q_strand))
                t += size + dt
                q += size + dq
    for k in blocks:
        blocks[k].sort()
    return blocks

BLOCKS = load_chain(CHAIN)
TS = {k: [x[0] for x in v] for k, v in BLOCKS.items()}

def lift(chrom, pos1):
    key = "chr" + str(chrom)
    lst = BLOCKS.get(key)
    if not lst:
        return None
    pos0 = int(pos1) - 1
    i = bisect.bisect_right(TS[key], pos0) - 1
    if i < 0:
        return None
    s, e, q, q_size, strand = lst[i]
    if s <= pos0 < e:
        off = pos0 - s
        if strand == "+":
            return q + off + 1
        return q_size - q - off
    return None

def main():
    require(EQTLGEN, "eQTLGen 原始文件")
    out = []

    gtex = {}
    dup_pos = 0
    with open(os.path.join(RES, "lead_pos.tsv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gtex[r["rsid"]] = {"chrom": r["chrom"], "pos": int(r["pos"]),
                               "ref": None, "alt": None, "organs": set()}
    for o in ORGANS:
        p = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                g = gtex.get(r["rsid"])
                if g is None:
                    gtex[r["rsid"]] = {"chrom": None, "pos": None,
                                       "ref": r["ref"].upper(), "alt": r["alt"].upper(),
                                       "organs": {o}}
                    continue
                rf, al = r["ref"].upper(), r["alt"].upper()
                if g["ref"] is None:
                    g["ref"], g["alt"] = rf, al
                elif (g["ref"], g["alt"]) != (rf, al):
                    dup_pos += 1
                g["organs"].add(o)
    have_pos = sum(1 for v in gtex.values() if v["pos"])
    print(f"[GTEx] lead rsid={len(gtex):,}  其中有 hg38 坐标={have_pos:,}  "
          f"等位在器官间不一致={dup_pos}")

    want = set(gtex)
    eqtl = defaultdict(dict)
    eqtl_allele = defaultdict(set)
    nrow = 0
    with gzip.open(EQTLGEN, "rt", encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t")
        h = next(rd)
        ix = {c: i for i, c in enumerate(h)}
        i_snp, i_ch, i_pos = ix["SNP"], ix["SNPChr"], ix["SNPPos"]
        i_a1, i_a2 = ix["AssessedAllele"], ix["OtherAllele"]
        for row in rd:
            nrow += 1
            s = row[i_snp]
            if s not in want:
                continue
            key = (row[i_ch], int(row[i_pos]))
            eqtl[s][key] = True
            eqtl_allele[s].add((row[i_a1].upper(), row[i_a2].upper()))
    print(f"[eQTLGen] 总行={nrow:,}  命中 lead rsid={len(eqtl):,}"
          f"（占 lead 的 {100*len(eqtl)/len(gtex):.1f}%）")

    stat = Counter()
    pos_diff = Counter()
    bad_examples = []
    for s, d in eqtl.items():
        g = gtex.get(s)
        if g is None or not g["pos"]:
            stat["无GTEx坐标"] += 1
            continue
        if len(d) > 1:
            stat["eQTLGen内部多位置"] += 1
        (ech, epos), = list(d.keys())[:1]
        p19 = lift(g["chrom"], g["pos"])
        if p19 is None:
            stat["GTEx坐标无法liftover"] += 1
            continue
        if str(ech) != str(g["chrom"]):
            stat["染色体不符"] += 1
            if len(bad_examples) < 8:
                bad_examples.append((s, f"chr{g['chrom']}->chr{ech}", g["pos"], epos))
            continue
        if p19 == epos:
            stat["位置一致"] += 1
        else:
            stat["位置不一致"] += 1
            pos_diff[abs(p19 - epos)] += 1
            if len(bad_examples) < 8:
                bad_examples.append((s, f"chr{g['chrom']}", f"lifted={p19}", f"eQTLGen={epos}"))

    tot = sum(stat.values())
    print("\n===== 位置核验（决定性）=====")
    for k, v in stat.most_common():
        print(f"  {k:<22} {v:>7,}  ({100*v/max(tot,1):>5.1f}%)")
    if pos_diff:
        print(f"  位置偏差分布(前 8): {pos_diff.most_common(8)}")
    print("  样例:")
    for b in bad_examples:
        print(f"    {b}")

    print("\n===== 等位一致性 =====")
    a_match = a_flip = a_pal = a_bad = a_na = 0
    for s in eqtl:
        g = gtex.get(s)
        if g is None or not g["ref"] or not g["alt"]:
            a_na += 1
            continue
        rf, al = g["ref"], g["alt"]
        pal = (rf == comp(al))
        if pal:
            a_pal += 1
        hit = False
        flip = False
        for (x, y) in eqtl_allele.get(s, ()):
            if {x, y} == {rf, al}:
                hit = True
                break
            if {x, y} == {comp(rf), comp(al)}:
                flip = True
        if hit:
            a_match += 1
        elif flip:
            a_flip += 1
        else:
            a_bad += 1
    nA = a_match + a_flip + a_bad + a_na
    print(f"  等位集合相同      {a_match:>7,} ({100*a_match/max(nA,1):.1f}%)")
    print(f"  链互补后相同      {a_flip:>7,} ({100*a_flip/max(nA,1):.1f}%)")
    print(f"  等位不符          {a_bad:>7,} ({100*a_bad/max(nA,1):.1f}%)")
    print(f"  无等位信息        {a_na:>7,}")
    print(f"  回文(A/T 或 C/G)  {a_pal:>7,} ({100*a_pal/max(nA,1):.1f}%)  "
          f"<- 链方向不可判，方向需靠 |Z| 或频率定夺")

    ok_pos = stat["位置一致"]
    print("\n===== 影响边界 =====")
    print(f"  位置精确一致的 lead: {ok_pos:,} / {len(eqtl):,} = "
          f"{100*ok_pos/max(len(eqtl),1):.2f}%")
    print(f"  → 若错位率/一致率只在位置一致子集上重算, 可用于判断 rsID 错配的影响上限")

    print("\n===== 主错位率 (E2/E3) 的回文敏感性 =====")
    print("        step3_*_mr.tsv 无 palindromic 列，跳过该检查。")
    for o in ORGANS:
        mp = os.path.join(RES, f"step3_{o}_mr.tsv")
        lp = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
        if not os.path.exists(mp) or not os.path.exists(lp):
            continue
        pal = {}
        with open(lp, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rf, al = r["ref"].upper(), r["alt"].upper()
                pal[r["rsid"]] = (rf == comp(al))
        g_all = [0, 0]
        g_np = [0, 0]
        g_p = [0, 0]
        with open(mp, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sd = str(r.get("sign_disc", "")).strip().lower()
                if sd not in ("true", "false"):
                    continue
                d = 1 if sd == "true" else 0
                isp = pal.get(r["rsid"])
                g_all[0] += d; g_all[1] += 1
                if isp is True:
                    g_p[0] += d; g_p[1] += 1
                elif isp is False:
                    g_np[0] += d; g_np[1] += 1
        if g_all[1] == 0:
            continue
        ra = g_all[0] / g_all[1]
        rn = g_np[0] / g_np[1] if g_np[1] else float("nan")
        rp = g_p[0] / g_p[1] if g_p[1] else float("nan")
        print(f"  {o:<10} 全部 {g_all[0]:>4}/{g_all[1]:>5}={100*ra:5.2f}%   "
              f"非回文 {g_np[0]:>4}/{g_np[1]:>5}={100*rn:5.2f}%   "
              f"回文 {g_p[0]:>3}/{g_p[1]:>4}={100*rp:5.2f}%   Δ(全部-非回文)={100*(ra-rn):+.3f}pp")
        out.append((f"palindromic_sensitivity", o, f"all={g_all[1]}/nonpal={g_np[1]}",
                    f"错位率 全部{100*ra:.2f}% vs 非回文{100*rn:.2f}%",
                    f"Δ={100*(ra-rn):+.3f}pp；回文占{100*g_p[1]/g_all[1]:.1f}%"))

    po = os.path.join(RES, "crossbuild_audit.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("audit\titem\tn\tpct\n")
        f.write(f"eQTLGen_total_rows\tall\t{nrow}\t\n")
        f.write(f"lead_rsid_GTEEx\tall\t{len(gtex)}\t\n")
        f.write(f"lead_rsid_matched_in_eQTLGen\tall\t{len(eqtl)}\t"
                f"{100*len(eqtl)/max(len(gtex),1):.4g}\n")
        for k, v in stat.most_common():
            f.write(f"position_check\t{k}\t{v}\t{100*v/max(tot,1):.4g}\n")
        for k, v in sorted(pos_diff.items()):
            f.write(f"position_gap_bp\t{k}\t{v}\t\n")
        f.write(f"allele\tidentical\t{a_match}\t{100*a_match/max(nA,1):.4g}\n")
        f.write(f"allele\tstrand_flipped\t{a_flip}\t{100*a_flip/max(nA,1):.4g}\n")
        f.write(f"allele\tmismatch\t{a_bad}\t{100*a_bad/max(nA,1):.4g}\n")
        f.write(f"allele\tpalindromic\t{a_pal}\t{100*a_pal/max(nA,1):.4g}\n")
        for r in out:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[4]}\n")
    print(f"\n[saved] {po}")

if __name__ == "__main__":
    main()

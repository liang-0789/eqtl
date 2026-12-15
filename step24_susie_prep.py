# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import gzip
import bisect
import argparse
from collections import defaultdict, Counter

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
CI = os.path.join(RES, "coloc_input")
WORK = os.path.join(REF, "susie")
CHAIN = os.path.join(REF, "hg38ToHg19.over.chain.gz")
PANEL = os.path.join(REF, "panel")
PLINK2 = os.path.join(REF, "plink2.exe")

def set_work(p):
    
    global WORK
    WORK = p
    print(f"[work] 输出目录切换为 {WORK}")

CHR_OF_INPUT = None

def coloc_file(layer, pair):
    if layer == "blood-tissue(enriched)":
        return os.path.join(CI, pair.replace("blood_vs_", "") + "_coloc_input.tsv")
    return os.path.join(CI, pair + "_coloc_input.tsv")

def pick_targets(all_pairs=False):
    
    keep, ctrl = [], []
    with open(os.path.join(RES, "lead_ld_coloc_pairs.tsv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("nsnps_ok") != "YES":
                continue
            if all_pairs:
                keep.append((r["layer"], r["pair"], r["gene"], r["ld_bin"], r["main_pp"]))
                continue
            if r["ld_bin"] == "<0.1" and r["main_pp"] == "H3":
                keep.append((r["layer"], r["pair"], r["gene"], r["ld_bin"], r["main_pp"]))
            elif r["ld_bin"] == ">=0.5" and r["main_pp"] == "H4":
                ctrl.append((r["layer"], r["pair"], r["gene"], r["ld_bin"], r["main_pp"]))
    if all_pairs:
        return keep, []
    import random
    rng = random.Random(20261013)
    by = defaultdict(list)
    for x in ctrl:
        by[x[0]].append(x)
    ctrl_s = []
    for lay in sorted(by):
        v = sorted(by[lay])
        ctrl_s += rng.sample(v, min(60, len(v)))
    return keep, sorted(ctrl_s)

_TCHROM = None

def true_chrom_map():
    
    global _TCHROM
    if _TCHROM is not None:
        return _TCHROM
    d = {}
    with open(os.path.join(RES, "lead_ld_pairs.tsv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            d[(r["layer"], r["pair"], r["gene"])] = str(r["chrom"])
    _TCHROM = d
    return d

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

class Lifter(object):
    def __init__(self, blocks):
        self.b = blocks
        self.ts = {k: [x[0] for x in v] for k, v in blocks.items()}

    def lift(self, chrom, pos1):
        key = "chr" + str(chrom)
        lst = self.b.get(key)
        if not lst:
            return None
        pos0 = int(pos1) - 1
        i = bisect.bisect_right(self.ts[key], pos0) - 1
        if i < 0:
            return None
        s, e, q, q_size, strand = lst[i]
        if s <= pos0 < e:
            off = pos0 - s
            if strand == "+":
                return q + off + 1
            return q_size - q - off
        return None

HEAD = ["snp", "gene", "ensg", "tissue", "chrom", "pos", "ref", "alt", "rsid",
        "maf_t", "beta_t", "se_t", "N_t", "maf_b", "beta_b", "se_b", "N_b", "sign_disc"]

def stage_prep(min_snps, resume=False, all_pairs=False):
    keep, ctrl = pick_targets(all_pairs)
    if all_pairs:
        print(f"[targets] ALL 配对（A9/A10 同一基数）= {len(keep):,}")
    else:
        print(f"[targets] r²<0.1 & H3 = {len(keep):,}   "
              f"r²>=0.5 & H4 阴性对照(抽样) = {len(ctrl):,}")
    targets = keep + ctrl

    loc = {}
    byfile = defaultdict(list)
    for i, (lay, pr, g, b, pp) in enumerate(targets):
        lid = f"L{i:05d}"
        f = coloc_file(lay, pr)
        loc[lid] = {"lid": lid, "layer": lay, "pair": pr, "gene": g, "bin": b,
                    "pp": pp, "file": f}
        byfile[f].append(lid)
    print(f"[plan] 需要扫描的 coloc_input 文件 = {len(byfile)}")

    os.makedirs(os.path.join(WORK, "raw"), exist_ok=True)
    os.makedirs(os.path.join(WORK, "ss"), exist_ok=True)
    os.makedirs(os.path.join(WORK, "extract"), exist_ok=True)

    n_have = sum(1 for l in loc if os.path.exists(os.path.join(WORK, "raw", l + ".tsv")))
    skip_scan = resume and n_have >= len(loc) * 0.9
    if skip_scan:
        print(f"[resume] raw 文件已齐备 ({n_have}/{len(loc)})，跳过 10 GB 扫描")

    for f, lids in ([] if skip_scan else byfile.items()):
        if not os.path.exists(f):
            print(f"  [MISS] {f}")
            continue
        want = {loc[l]["gene"]: 0 for l in lids}
        g2l = defaultdict(list)
        for l in lids:
            g2l[loc[l]["gene"]].append(l)
        handles = {}

        def h_of(l):
            h = handles.get(l)
            if h is None:
                h = open(os.path.join(WORK, "raw", l + ".tsv"), "w", encoding="utf-8")
                h.write("\t".join(HEAD) + "\n")
                handles[l] = h
            return h

        n_line = 0
        with open(f, encoding="utf-8-sig") as fh:
            rd = csv.reader(fh, delimiter="\t")
            hdr = next(rd)
            if hdr[:len(HEAD)] != HEAD:
                print(f"  [warn] 表头不一致: {os.path.basename(f)} -> {hdr[:6]}")
                idx = {c: i for i, c in enumerate(hdr)}
            else:
                idx = {c: i for i, c in enumerate(HEAD)}
            ig, ic = idx["ensg"], idx["chrom"]
            cols = [idx[c] for c in HEAD]
            for row in rd:
                n_line += 1
                g = row[ig]
                if g not in want:
                    continue
                want[g] += 1
                line = "\t".join(row[c] for c in cols) + "\n"
                for l in g2l[g]:
                    h_of(l).write(line)
        for h in handles.values():
            h.close()
        n_row = sum(want.values())
        print(f"  [scan] {os.path.basename(f):<42} rows={n_line:>11,}  "
              f"命中基因={sum(1 for v in want.values() if v)}/{len(want)}  "
              f"命中行={n_row:,}", flush=True)

    require(CHAIN, "hg38->hg19 chain 文件")
    lf = Lifter(load_chain(CHAIN))
    tch = true_chrom_map()
    chr_ids = defaultdict(set)
    n_manifest = 0
    stats = {"loci": 0, "no_raw": 0, "snps": 0, "lift_fail": 0, "dup_pos": 0,
             "below_min": 0, "no_tchrom": 0}
    codemap = defaultdict(Counter)
    with open(os.path.join(WORK, "loci.tsv"), "w", encoding="utf-8") as fm:
        fm.write("locus_id\tlayer\tpair\tgene\tld_bin\tcoloc_pp\tinput_file\t"
                 "chrom\tn_snps_raw\tn_snps_lift\tn_snps_final\n")
        for lid in sorted(loc):
            meta = loc[lid]
            chrom = tch.get((meta["layer"], meta["pair"], meta["gene"]))
            if chrom is None:
                stats["no_tchrom"] += 1
                continue
            rp = os.path.join(WORK, "raw", lid + ".tsv")
            if not os.path.exists(rp):
                stats["no_raw"] += 1
                continue
            out = []
            seen = set()
            n_raw = n_lift = 0
            with open(rp, encoding="utf-8") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                for r in rd:
                    n_raw += 1
                    codemap[os.path.basename(meta["file"])][(r["chrom"], chrom)] += 1
                    p19 = lf.lift(chrom, r["pos"])
                    if p19 is None:
                        stats["lift_fail"] += 1
                        continue
                    n_lift += 1
                    key = f"{chrom}:{p19}"
                    if key in seen:
                        stats["dup_pos"] += 1
                        continue
                    seen.add(key)
                    out.append(f"{key}\t{r['rsid']}\t{chrom}\t{p19}\t{r['ref']}\t{r['alt']}\t"
                               f"{r['maf_t']}\t{r['beta_t']}\t{r['se_t']}\t{r['N_t']}\t"
                               f"{r['maf_b']}\t{r['beta_b']}\t{r['se_b']}\t{r['N_b']}")
            if len(out) < min_snps:
                stats["below_min"] += 1
                os.remove(rp)
                continue
            with open(os.path.join(WORK, "ss", lid + ".tsv"), "w", encoding="utf-8") as fo:
                fo.write("snp\trsid\tchrom\tpos19\tref\talt\t"
                         "maf_t\tbeta_t\tse_t\tN_t\tmaf_b\tbeta_b\tse_b\tN_b\n")
                fo.write("\n".join(out) + "\n")
            with open(os.path.join(WORK, "extract", lid + ".txt"), "w",
                      encoding="utf-8") as fo:
                fo.write("\n".join(x.split("\t")[0] for x in out) + "\n")
            chr_ids[str(chrom)].update(x.split("\t")[0] for x in out)
            stats["loci"] += 1
            stats["snps"] += len(out)
            fm.write(f"{lid}\t{meta['layer']}\t{meta['pair']}\t{meta['gene']}\t"
                     f"{meta['bin']}\t{meta['pp']}\t{os.path.basename(meta['file'])}\t"
                     f"{chrom}\t{n_raw}\t{n_lift}\t{len(out)}\n")
            n_manifest += 1
            os.remove(rp)
    for c, s in chr_ids.items():
        with open(os.path.join(PANEL, "susie_ids_chr" + str(c) + ".txt"), "w",
                  encoding="utf-8") as fo:
            fo.write("\n".join(sorted(s, key=lambda z: int(z.split(":")[1]))) + "\n")
    print(f"[prep] 有效座位={stats['loci']}  (跳过: 无原始行={stats['no_raw']}, "
          f"<{min_snps} SNPs={stats['below_min']})")
    print(f"[prep] 变异: liftover 失败={stats['lift_fail']:,}  同位置去重={stats['dup_pos']:,}")
    print(f"[prep] 无真染色体映射跳过={stats['no_tchrom']}")
    print("[prep] 一致性核查: 源文件 chrom 列(代码) -> 真实染色体 的映射")
    for f, cm in sorted(codemap.items()):
        mp = {}
        for (code, tc), n in cm.items():
            mp.setdefault(code, set()).add(tc)
        multi = {k: sorted(v) for k, v in mp.items() if len(v) > 1}
        ident = sorted(k for k, v in mp.items() if list(v) == [k])
        print(f"   {f:<42} 代码数={len(mp):>3}  恒等映射={len(ident):>3}  "
              f"跨染色体冲突={len(multi)}")
        if multi:
            print(f"      ⚠ 冲突明细: {dict(list(multi.items())[:5])}")
    print(f"[prep] 染色体提取清单写入 {PANEL}\\susie_ids_chr<N>.txt")
    print(f"[saved] {os.path.join(WORK, 'loci.tsv')}")

def stage_filter():
    
    snplist = {}
    for c in range(1, 23):
        p = os.path.join(PANEL, f"su_chr{c}.snplist")
        if os.path.exists(p):
            with open(p, encoding="utf-8") as f:
                snplist[str(c)] = set(x.strip() for x in f if x.strip())
    print(f"[filter] 可用染色体 snplist: {sorted(snplist, key=int)}")
    rows = []
    with open(os.path.join(WORK, "loci.tsv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    out = []
    drop = 0
    for m in rows:
        lid, ch = m["locus_id"], m["chrom"]
        p = os.path.join(WORK, "ss", lid + ".tsv")
        if not os.path.exists(p):
            continue
        present = snplist.get(ch)
        if present is None:
            drop += 1
            continue
        keep = []
        with open(p, encoding="utf-8") as f:
            hdr = f.readline()
            for line in f:
                if line.split("\t", 1)[0] in present:
                    keep.append(line.rstrip("\n"))
        if len(keep) < 200:
            drop += 1
            continue
        with open(p, "w", encoding="utf-8") as f:
            f.write(hdr)
            f.write("\n".join(keep) + "\n")
        with open(os.path.join(WORK, "extract", lid + ".txt"), "w",
                  encoding="utf-8") as f:
            f.write("\n".join(x.split("\t")[0] for x in keep) + "\n")
        m["n_snps_final"] = len(keep)
        out.append(m)
    with open(os.path.join(WORK, "loci.tsv"), "w", encoding="utf-8") as f:
        f.write("locus_id\tlayer\tpair\tgene\tld_bin\tcoloc_pp\tinput_file\t"
                "chrom\tn_snps_raw\tn_snps_lift\tn_snps_final\n")
        for m in out:
            f.write("\t".join(str(m[k]) for k in
                              ["locus_id", "layer", "pair", "gene", "ld_bin",
                               "coloc_pp", "input_file", "chrom", "n_snps_raw",
                               "n_snps_lift", "n_snps_final"]) + "\n")
    print(f"[filter] 保留座位={len(out):,}  丢弃={drop}")

def stage_ld(only=None):
    
    import subprocess
    require(PLINK2, "plink2 可执行文件")
    rows = []
    with open(os.path.join(WORK, "loci.tsv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if only:
        rows = [r for r in rows if r["locus_id"] in only]
    os.makedirs(os.path.join(WORK, "geno"), exist_ok=True)
    ok = fail = 0
    for i, m in enumerate(rows):
        lid, ch = m["locus_id"], m["chrom"]
        pre = os.path.join(PANEL, f"pn_chr{ch}")
        if not os.path.exists(pre + ".pgen"):
            fail += 1
            continue
        o = os.path.join(WORK, "geno", lid)
        cmd = [PLINK2, "--pfile", pre,
               "--extract", os.path.join(WORK, "extract", lid + ".txt"),
               "--export", "A", "--out", o]
        r = subprocess.run(cmd, capture_output=True, text=True,
                           creationflags=0x08000000)
        if r.returncode != 0 or not os.path.exists(o + ".raw"):
            fail += 1
            if fail <= 5:
                print(f"  [FAIL] {lid} chr{ch}: {(r.stderr or '')[-200:]}")
            continue
        ok += 1
        if (i + 1) % 100 == 0:
            print(f"  ... {i+1}/{len(rows)}  ok={ok} fail={fail}", flush=True)
    print(f"[ld] 导出完成 ok={ok} fail={fail}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["prep", "filter", "ld"], default="prep")
    ap.add_argument("--min-snps", type=int, default=200)
    ap.add_argument("--resume", action="store_true",
                    help="raw 文件已存在时跳过 10 GB 扫描")
    ap.add_argument("--only", default=None, help="逗号分隔的 locus_id 列表（调试用）")
    ap.add_argument("--all", action="store_true",
                    help="取 lead_ld_coloc_pairs.tsv 全部行（全量重推 A9/A10 三层对比）")
    ap.add_argument("--work", default=None, help="中间产物输出目录")
    a = ap.parse_args()
    if a.work:
        set_work(a.work)
    if a.stage == "prep":
        stage_prep(a.min_snps, a.resume, a.all)
    elif a.stage == "filter":
        stage_filter()
    else:
        stage_ld(a.only.split(",") if a.only else None)

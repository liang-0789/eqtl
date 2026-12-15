# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import random
import subprocess
from collections import defaultdict, Counter

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
PANEL = os.path.join(REF, "panel")
WORK = os.path.join(REF, "audit")
PLINK2 = os.path.join(REF, "plink2.exe")
CHROMS = ["1", "2", "5", "6", "7", "8", "11", "12", "16", "17", "19"]
ORGANS = ["kidney", "colon", "esophagus", "atrium", "blood"]
GWS = 5e-8

def rd(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def load_leads():
    d = {}
    for o in ORGANS:
        p = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
        if os.path.exists(p):
            d[o] = {r["gene_id"]: r for r in rd(p)}
    return d

def main():
    os.makedirs(WORK, exist_ok=True)
    out = []
    pairs = [r for r in rd(os.path.join(RES, "lead_ld_pairs.tsv"))
             if r["status"] == "OK" and r.get("r2")]
    for r in pairs:
        r["r2"] = float(r["r2"])
    print(f"[load] lead_ld_pairs 可用配对 = {len(pairs):,}")

    leads = load_leads()
    print("\n===== C. lead 显著性 / 功效 =====")
    for o in ORGANS:
        if o not in leads:
            continue
        v = list(leads[o].values())
        pv = [gv(r, "pvalue") for r in v if gv(r, "pvalue") is not None]
        gws = sum(1 for x in pv if x < GWS)
        zs = sorted(abs(gv(r, "beta") / gv(r, "se")) for r in v
                    if gv(r, "se") and gv(r, "beta") is not None)
        print(f"  {o:<10} eGene={len(v):>6}  达全基因组显著={gws:>6} "
              f"({100*gws/max(len(pv),1):.1f}%)  |z|中位={zs[len(zs)//2]:.2f} "
              f"q10={zs[len(zs)//10]:.2f}")
        out.append(("C_lead_GWS", o, f"{gws}/{len(pv)}",
                    f"{100*gws/max(len(pv),1):.1f}%", f"|z|中位={zs[len(zs)//2]:.2f}"))

    print("\n===== D. 同/异 lead 层的功效是否对等 =====")
    print("  （口径：两器官 eGene 交集中，lead rsid 相同=同 lead；功效代理=两臂较弱一方 |z|）")
    TP = [("kidney", "colon"), ("kidney", "esophagus"), ("kidney", "atrium"),
          ("colon", "esophagus"), ("colon", "atrium"), ("esophagus", "atrium"),
          ("blood", "kidney"), ("blood", "colon"), ("blood", "esophagus"), ("blood", "atrium")]
    agg = {"same": [], "diff": []}
    for oa, ob in TP:
        if oa not in leads or ob not in leads:
            continue
        shared = set(leads[oa]) & set(leads[ob])
        for g in shared:
            ga, gb = leads[oa][g], leads[ob][g]
            za = abs(gv(ga, "beta") / gv(ga, "se")) if (gv(ga, "se") and gv(ga, "beta") is not None) else None
            zb = abs(gv(gb, "beta") / gv(gb, "se")) if (gv(gb, "se") and gv(gb, "beta") is not None) else None
            if za is None or zb is None:
                continue
            key = "same" if ga["rsid"] == gb["rsid"] else "diff"
            agg[key].append(min(za, zb))
    for k in ("same", "diff"):
        v = agg[k]
        if not v:
            continue
        v.sort()
        print(f"  {k:<5} n={len(v):>6}  |z|中位={v[len(v)//2]:>6.2f}  "
              f"q25={v[len(v)//4]:>6.2f}  q75={v[3*len(v)//4]:>6.2f}")
    if agg["same"] and agg["diff"]:
        a, b = agg["same"], agg["diff"]
        ms, md = a[len(a)//2], b[len(b)//2]
        out.append(("D_power_balance", "10 个组织对合并",
                    f"same_n={len(a)}/diff_n={len(b)}",
                    f"|z|中位 {ms:.2f} vs {md:.2f}", f"比值={ms/md:.3f}"))

    print("\n===== B. r² 与物理距离 =====")
    x = []
    for r in pairs:
        try:
            d = abs(int(r["pos19_a"]) - int(r["pos19_b"]))
        except Exception:
            continue
        x.append((d, r["r2"]))
    x.sort()
    bins = [(0, 10_000), (10_000, 50_000), (50_000, 100_000), (100_000, 250_000),
            (250_000, 500_000), (500_000, 10**9)]
    for lo, hi in bins:
        v = [r2 for d, r2 in x if lo <= d < hi]
        if len(v) < 20:
            continue
        v.sort()
        med = v[len(v)//2]
        hi5 = sum(1 for a in v if a >= 0.5) / len(v)
        print(f"  距离 {lo/1000:>6.0f}–{hi/1000 if hi<10**9 else 99999:>6.0f} kb  "
              f"n={len(v):>5}  r²中位={med:.3f}  r²>=0.5 占 {100*hi5:.1f}%")
        out.append(("B_r2_distance", f"{lo}-{hi}", f"n={len(v)}",
                    f"r²中位={med:.3f}", f">=0.5占{100*hi5:.1f}%"))

    print("\n===== A. LD 阴性对照：同染色体跨基因打乱配对 =====")
    rng = random.Random(20261013)
    bychr = defaultdict(list)
    for r in pairs:
        ch = r["chrom"]
        if ch not in CHROMS:
            continue
        bychr[ch].append((r["gene"], r["pos19_a"], r["rsid_a"], r["pos19_b"], r["rsid_b"], r["r2"]))
    real_ids = defaultdict(set)
    shuf_ids = defaultdict(set)
    real_pairs, shuf_pairs = [], []
    MIN_SEP = 5_000_000
    for ch, v in bychr.items():
        v = sorted(v, key=lambda z: z[0])
        for (g, pa, ra, pb, rb, r2) in v:
            pa_pos = int(pa)
            cand = None
            for _ in range(40):
                j = rng.randrange(len(v))
                if v[j][0] == g:
                    continue
                if abs(int(v[j][1]) - pa_pos) < MIN_SEP:
                    continue
                cand = v[j]
                break
            if cand is None:
                continue
            real_pairs.append((ch, f"{ch}:{pa}", f"{ch}:{pb}", r2, g))
            shuf_pairs.append((ch, f"{ch}:{pa}", f"{ch}:{cand[1]}", None, g))
            real_ids[ch].update([f"{ch}:{pa}", f"{ch}:{pb}"])
            shuf_ids[ch].update([f"{ch}:{pa}", f"{ch}:{cand[1]}"])
    NMAX = 1200
    if len(real_pairs) > NMAX:
        sel = rng.sample(range(len(real_pairs)), NMAX)
        real_pairs = [real_pairs[i] for i in sel]
        shuf_pairs = [shuf_pairs[i] for i in sel]
    need = defaultdict(set)
    for ch, a, b, _, _ in real_pairs + shuf_pairs:
        need[ch].update([a, b])
    print(f"  [plan] 真实对={len(real_pairs):,}  打乱对={len(shuf_pairs):,}  "
          f"涉及染色体={sorted(need, key=int)}")

    def run_r2(tag, plist):
        r2map = {}
        for ch in sorted(need, key=int):
            pre = os.path.join(PANEL, f"pn_chr{ch}")
            if not os.path.exists(pre + ".pgen"):
                print(f"    chr{ch}: 面板缺失, 跳过"); continue
            ids = os.path.join(WORK, f"{tag}_chr{ch}.txt")
            with open(ids, "w", encoding="utf-8") as f:
                f.write("\n".join(sorted(need[ch])) + "\n")
            o = os.path.join(WORK, f"{tag}_chr{ch}")
            cmd = [PLINK2, "--pfile", pre, "--extract", ids,
                   "--r2-unphased", "--ld-window", "99999999",
                   "--ld-window-kb", "1000000", "--ld-window-r2", "0",
                   "--out", o]
            r = subprocess.run(cmd, capture_output=True, text=True,
                               creationflags=0x08000000)
            vc = o + ".vcor"
            if not os.path.exists(vc):
                print(f"    chr{ch}: 失败 {(r.stderr or '')[-160:]}"); continue
            with open(vc, encoding="utf-8") as f:
                h = f.readline().split()
                ia, ib = h.index("ID_A"), h.index("ID_B")
                ir = h.index("UNPHASED_R2") if "UNPHASED_R2" in h else None
                if ir is None:
                    for i, c in enumerate(h):
                        if "R2" in c.upper():
                            ir = i; break
                for line in f:
                    p = line.split()
                    r2map[(p[ia], p[ib])] = float(p[ir])
                    r2map[(p[ib], p[ia])] = float(p[ir])
        return r2map

    rmap = run_r2("real", real_pairs)
    smap = run_r2("shuf", shuf_pairs)
    rv = [rmap.get((a, b)) for _, a, b, _, _ in real_pairs]
    sv = [smap.get((a, b)) for _, a, b, _, _ in shuf_pairs]
    rv = [x for x in rv if x is not None]
    sv = [x for x in sv if x is not None]
    if rv and sv:
        rv.sort(); sv.sort()
        mr = rv[len(rv)//2]; ms = sv[len(sv)//2]
        print(f"  真实配对 (基因内两器官 lead): n={len(rv):>5}  r²中位={mr:.3f}  "
              f">=0.5 占 {100*sum(1 for x in rv if x>=0.5)/len(rv):.1f}%")
        print(f"  打乱配对 (同染色体跨基因)  : n={len(sv):>5}  r²中位={ms:.3f}  "
              f">=0.5 占 {100*sum(1 for x in sv if x>=0.5)/len(sv):.1f}%")
        print(f"  >> 打乱后 r² 中位下降 {mr-ms:.3f}；残留 {100*ms/max(mr,1e-9):.1f}%")
        out.append(("A_LD_negative_control", "real_vs_shuffled",
                    f"n={len(rv)}/{len(sv)}", f"r²中位 {mr:.3f} vs {ms:.3f}",
                    f"打乱后>={0.5}占{100*sum(1 for x in sv if x>=0.5)/len(sv):.1f}%"))

    print("\n===== E. lead_ld_pairs.tsv 的口径（备查）=====")
    print("  说明: 该文件**只收录异 lead 对**（同 lead 的 r²≡1，构建时未纳入），")
    print("        故 A11 的 r² 统计天然只针对异 lead 对，与 A9/A10 的同 lead 层不冲突。")
    for layer in ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]:
        sub = [r for r in pairs if r["layer"] == layer]
        if not sub:
            continue
        dr2 = sorted(r["r2"] for r in sub)
        med = dr2[len(dr2)//2]
        print(f"  {layer:<24} 对={len(sub):>5}  r²中位={med:.3f}  "
              f"r²>=0.5 占 {100*sum(1 for x in dr2 if x>=0.5)/len(dr2):.1f}%  "
              f"r²<0.1 占 {100*sum(1 for x in dr2 if x<0.1)/len(dr2):.1f}%")
        out.append(("E_difflead_r2_profile", layer, f"n={len(sub)}",
                    f"r²中位={med:.3f}",
                    f">=0.5占{100*sum(1 for x in dr2 if x>=0.5)/len(dr2):.1f}%"))

    po = os.path.join(RES, "measure_audit.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("audit\titem\tn\tvalue\tnote\n")
        for r in out:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"\n[saved] {po}")

if __name__ == "__main__":
    main()

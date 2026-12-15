# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import random
import subprocess
from collections import defaultdict

from _paths import REF, require        # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
WA = os.path.join(REF, "susie_all")
PANEL = os.path.join(REF, "panel")
WORK = os.path.join(REF, "toptie")
PLINK2 = os.path.join(REF, "plink2.exe")
WIN = 100_000
NMAX = 500

def main():
    os.makedirs(WORK, exist_ok=True)
    require(PLINK2, "plink2 可执行文件")
    loci = list(csv.DictReader(open(os.path.join(WA, "loci.tsv"), encoding="utf-8"),
                               delimiter="\t"))
    lead = {}
    with open(os.path.join(RES, "lead_ld_pairs.tsv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            lead[(r["layer"], r["pair"], r["gene"])] = (r["pos19_a"], r["pos19_b"], r["r2"])

    cand = []
    for m in loci:
        if m["ld_bin"] != "<0.1":
            continue
        f = os.path.join(WA, "ss", m["locus_id"] + ".tsv")
        if not os.path.exists(f):
            continue
        lp = lead.get((m["layer"], m["pair"], m["gene"]))
        if lp is None:
            continue
        pa, pb = int(lp[0]), int(lp[1])
        lo, hi = min(pa, pb) - WIN, max(pa, pb) + WIN
        rec = []
        with open(f, encoding="utf-8") as fh:
            fh.readline()
            for line in fh:
                p = line.split("\t")
                if len(p) < 14:
                    continue
                try:
                    pos = int(p[3])
                    if pos < lo or pos > hi:
                        continue
                    bt, st = float(p[7]), float(p[8])
                    bb, sb = float(p[11]), float(p[12])
                except Exception:
                    continue
                rec.append((p[2], pos,
                            abs(bt / st) if st > 0 else -1,
                            abs(bb / sb) if sb > 0 else -1))
        if len(rec) < 5:
            continue
        zt = sorted((x[2], x[1], x[0]) for x in rec if x[2] >= 0)
        zb = sorted((x[3], x[1], x[0]) for x in rec if x[3] >= 0)
        if len(zt) < 2 or len(zb) < 2:
            continue
        rt = zt[-2][0] / zt[-1][0] if zt[-1][0] else 0
        rb = zb[-2][0] / zb[-1][0] if zb[-1][0] else 0
        if max(rt, rb) < 0.9:
            continue
        if rt >= rb:
            ch, p1, p2 = zt[-1][2], zt[-1][1], zt[-2][1]
        else:
            ch, p1, p2 = zb[-1][2], zb[-1][1], zb[-2][1]
        cand.append((m["locus_id"], ch, f"{ch}:{p1}", f"{ch}:{p2}", max(rt, rb)))

    print(f"[plan] r²<0.1 且含近并列(top2/top1>=0.9)的座位 = {len(cand):,}")
    rng = random.Random(20261013)
    if len(cand) > NMAX:
        cand = rng.sample(cand, NMAX)
    need = defaultdict(set)
    for _, ch, a, b, _ in cand:
        need[ch].update([a, b])

    r2map = {}
    for ch in sorted(need, key=int):
        pre = os.path.join(PANEL, f"pn_chr{ch}")
        if not os.path.exists(pre + ".pgen"):
            continue
        ids = os.path.join(WORK, f"tie_chr{ch}.txt")
        with open(ids, "w", encoding="utf-8") as f:
            f.write("\n".join(sorted(need[ch])) + "\n")
        o = os.path.join(WORK, f"tie_chr{ch}")
        r = subprocess.run([PLINK2, "--pfile", pre, "--extract", ids,
                            "--r2-unphased", "--ld-window", "99999999",
                            "--ld-window-kb", "1000000", "--ld-window-r2", "0",
                            "--out", o], capture_output=True, text=True,
                           creationflags=0x08000000)
        vc = o + ".vcor"
        if not os.path.exists(vc):
            print(f"  chr{ch} 失败 {(r.stderr or '')[-140:]}")
            continue
        with open(vc, encoding="utf-8") as fh:
            h = fh.readline().split()
            ia, ib = h.index("ID_A"), h.index("ID_B")
            ir = [i for i, c in enumerate(h) if "R2" in c.upper()][0]
            for line in fh:
                p = line.split()
                r2map[(p[ia], p[ib])] = float(p[ir])
    vals = []
    for lid, ch, a, b, tie in cand:
        v = r2map.get((a, b))
        if v is None:
            v = r2map.get((b, a))
        if v is not None:
            vals.append((v, tie, lid))
    if not vals:
        print("无可用 r² 结果"); return
    vals.sort()
    v = sorted(x[0] for x in vals)
    n = len(v)
    print(f"\n===== top1 与 top2 之间的 r²（n={n}）=====")
    print(f"  中位={v[n//2]:.3f}  q10={v[n//10]:.3f}  q25={v[n//4]:.3f}  "
          f"q75={v[3*n//4]:.3f}  q90={v[9*n//10]:.3f}")
    for lo, hi, lab in [(0, 0.1, "<0.1（=两个独立信号 -> 归属翻转会真改分箱）"),
                        (0.1, 0.5, "0.1-0.5"),
                        (0.5, 1.01, ">=0.5（=同一信号换标签 -> 分箱稳健）")]:
        k = sum(1 for x in v if lo <= x < hi)
        print(f"   r² {lab:<46} {k:>5} ({100*k/n:.1f}%)")
    print("\n判读：若绝大多数落在 >=0.5，则 step29 的近并列只是标签抖动，r² 分层结论不受影响；")
    print("      若相当比例落在 <0.1，则需在正文声明 lead 归属不确定带来的分箱噪声。")

    po = os.path.join(RES, "toptie_ld.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("metric\tvalue\tn\n")
        f.write(f"median_r2_top1_top2\t{v[n//2]:.6g}\t{n}\n")
        for lo, hi, lab in [(0, 0.1, "lt_0.1"), (0.1, 0.5, "0.1_0.5"), (0.5, 1.01, "ge_0.5")]:
            k = sum(1 for x in v if lo <= x < hi)
            f.write(f"frac_{lab}\t{k/n:.6g}\t{k}\n")
    print(f"[saved] {po}")

if __name__ == "__main__":
    main()

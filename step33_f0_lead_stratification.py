# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]

EXPECT = {"same_n": 1195, "same_d": 31, "diff_n": 5938, "diff_d": 796}

def rd(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def istrue(v):
    return str(v).strip().lower() == "true"

def main():
    blood = {}
    for r in rd(os.path.join(RES, "gtexv10_blood_leads.tsv")):
        blood[r["gene_id"]] = r["rsid"]

    rows = []
    tot = {"same": [0, 0], "diff": [0, 0]}
    for organ in ORGANS:
        s = [0, 0]
        d = [0, 0]
        for r in rd(os.path.join(RES, "step3_%s_mr.tsv" % organ)):
            b = blood.get(r["ensg"])
            if b is None:
                continue
            grp = "same" if (b and b == r["rsid"]) else "diff"
            hit = 1 if istrue(r["sign_disc"]) else 0
            tot[grp][0] += 1
            tot[grp][1] += hit
            if grp == "same":
                s[0] += 1
                s[1] += hit
            else:
                d[0] += 1
                d[1] += hit
        rows.append(("organ", organ, "同lead", s[0], s[1], s[1] / s[0] if s[0] else float("nan")))
        rows.append(("organ", organ, "异lead", d[0], d[1], d[1] / d[0] if d[0] else float("nan")))
        print("  %-10s same %4d/%4d=%.2f%%   diff %4d/%4d=%.2f%%"
              % (organ, s[1], s[0], 100 * s[1] / s[0], d[1], d[0], 100 * d[1] / d[0]), flush=True)

    n_all = tot["same"][0] + tot["diff"][0]
    d_all = tot["same"][1] + tot["diff"][1]
    rows.append(("ALL_F0", "ALL", "同lead", tot["same"][0], tot["same"][1],
                 tot["same"][1] / tot["same"][0]))
    rows.append(("ALL_F0", "ALL", "异lead", tot["diff"][0], tot["diff"][1],
                 tot["diff"][1] / tot["diff"][0]))
    rows.append(("ALL_F0", "ALL", "合计", n_all, d_all, d_all / n_all))
    share = tot["diff"][1] / d_all
    rows.append(("ALL_F0", "ALL", "异lead占错位比", n_all, d_all, share))

    po = os.path.join(RES, "f0_lead_stratification.tsv")
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("scope\torgan\tstratum\tn\tn_disc\trate\n")
        for a, b, c, d, e, f in rows:
            fo.write("%s\t%s\t%s\t%d\t%d\t%.6g\n" % (a, b, c, d, e, f))
    print("[saved]", po)

    print("\n=== 自检（预期值）===")
    ok = True
    for key, got in (("same_n", tot["same"][0]), ("same_d", tot["same"][1]),
                     ("diff_n", tot["diff"][0]), ("diff_d", tot["diff"][1])):
        flag = "OK" if got == EXPECT[key] else "MISMATCH"
        ok &= got == EXPECT[key]
        print("  %-8s 期望 %5d  实测 %5d  %s" % (key, EXPECT[key], got, flag))
    print("  异lead占错位比 = %.4f (预期约 0.96)" % share)
    if not ok:
        print("[FAIL] 重算值与预期不一致——上游 step3 可能已重跑，请同步更新下游输出。")
        sys.exit(1)
    print("[PASS] F0 分层与预期一致")

if __name__ == "__main__":
    main()

# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, math, json
import numpy as np
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

RES = _paths.RES
SRC = os.path.join(RES, "step1_blood_vs_kidney.tsv")
GTEX_N = 73

def se_from_p(b, p):
    
    if b is None or p is None or p <= 0:
        return None
    z = stats.norm.isf(min(max(p / 2.0, 1e-300), 0.999999))
    if not math.isfinite(z) or abs(z) < 1e-9:
        return None
    return abs(b) / z

def bh_fdr(ps):
    ps = np.asarray(ps, dtype=float)
    n = len(ps)
    order = np.argsort(ps)
    ranked = ps[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out

def main():
    rows = []
    with open(SRC, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if not fl[ix["b_kidney"]]:
                continue
            def g(c, cast=float):
                v = fl[ix[c]]
                return cast(v) if v not in ("", None) else None
            rows.append(dict(
                gene=fl[ix["gene"]],
                n_blood=float(fl[ix["n_blood"]]) if fl[ix["n_blood"]] else None,
                b_b=g("b_blood"), p_b=g("p_blood"),
                b_k=g("b_kidney"), p_k=g("p_kidney")))

    out, zds, pds = [], [], []
    for r in rows:
        se_b = se_from_p(r["b_b"], r["p_b"])
        se_k = se_from_p(r["b_k"], r["p_k"])
        if se_b is None or se_k is None:
            continue
        denom = math.sqrt(se_b ** 2 + se_k ** 2)
        if denom <= 0:
            continue
        z_diff = (r["b_b"] - r["b_k"]) / denom
        p_diff = 2 * (1 - stats.norm.cdf(abs(z_diff)))

        sign_disc = (r["b_b"] * r["b_k"] < 0)
        out.append(dict(**r, se_b=se_b, se_k=se_k,
                        z_diff=z_diff, p_diff=p_diff,
                        sign_discordant=sign_disc))
        zds.append(z_diff); pds.append(p_diff)

    q = bh_fdr(pds)
    for r, qq in zip(out, q):
        r["q_diff"] = float(qq)

    disc = [r for r in out if r["sign_discordant"]]
    disc_sig = [r for r in disc if r["q_diff"] < 0.05]

    summary = {
        "paired_genes": len(out),
        "sign_discordant": len(disc),
        "sign_discordance_rate": round(len(disc) / max(len(out), 1), 4),
        "discordant_significant_after_FDR": len(disc_sig),
        "median_n_blood": float(np.median([r["n_blood"] for r in out if r["n_blood"]])),
        "gtex_n": GTEX_N,
        "power_gap_x": round(float(np.median([r["n_blood"] for r in out if r["n_blood"]])) / GTEX_N, 1),
    }

    po = os.path.join(RES, "step1_calibration.tsv")
    cols = ["gene","n_blood","b_b","p_b","b_k","p_k","se_b","se_k","z_diff","p_diff","q_diff",
            "sign_discordant"]
    with open(po, "w", encoding="utf-8") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in out:
            fo.write("\t".join("" if r.get(c) is None else (f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]))
                               for c in cols) + "\n")

    json.dump(summary, open(os.path.join(RES, "step1_calibration_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)

    print("===== Step1b calibration =====")
    for k, v in summary.items():
        print(f"  {k:55s}: {v}")
    print("\n-- top 15 discordant (by z_diff) --")
    print(f"{'gene':<12}{'b_blood':>10}{'b_kidney':>10}{'z_diff':>9}{'q_diff':>10}")
    for r in sorted(disc, key=lambda x: -abs(x["z_diff"]))[:15]:
        print(f"{r['gene']:<12}{r['b_b']:>10.4f}{r['b_k']:>10.4f}{r['z_diff']:>9.2f}"
              f"{r['q_diff']:>10.3g}")
    print(f"\n[saved] {po}")

if __name__ == "__main__":
    main()

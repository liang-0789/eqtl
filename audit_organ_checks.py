# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import os, sys, math
import numpy as np
from scipy.stats import norm

sys.stdout.reconfigure(encoding="utf-8")
RES = _paths.RES
ORGANS = ["kidney", "colon", "esophagus", "atrium"]
RIBO_EXTRA = {"TMA7", "USMG5", "ATP5MD"}

def is_ribo(sym):
    return sym.startswith("RPL") or sym.startswith("RPS") or sym in RIBO_EXTRA

def is_pal(ref, alt):
    s = {ref.upper(), alt.upper()}
    return s == {"A", "T"} or s == {"C", "G"}

def load_step3(o):
    p = os.path.join(RES, f"step3_{o}_mr.tsv")
    if not os.path.exists(p):
        return None
    rows = []
    with open(p, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["sign_disc"]:
                continue
            try:
                rows.append(dict(
                    gene=fl[ix["gene"]], ensg=fl[ix["ensg"]], rsid=fl[ix["rsid"]],
                    b_blood=float(fl[ix["b_blood"]]), se_blood=float(fl[ix["se_blood"]]),
                    b_tissue=float(fl[ix["b_tissue"]]), se_tissue=float(fl[ix["se_tissue"]]),
                    z_blood=abs(float(fl[ix["z_blood"]])), z_tissue=abs(float(fl[ix["z_tissue"]])),
                    q=(float(fl[ix["q_diff"]]) if fl[ix["q_diff"]] not in ("", "nan") else float("nan")),
                    tpm=(float(fl[ix["tpm"]]) if fl[ix["tpm"]] not in ("", "nan") else float("nan")),
                    disc=(fl[ix["sign_disc"]].strip().lower() in ("true", "1", "yes"))))
            except Exception:
                continue
    return rows

def load_leads(o):
    p = os.path.join(RES, f"gtexv10_{o}_leads.tsv")
    if not os.path.exists(p):
        return {}
    out = {}
    with open(p, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= ix["alt"]:
                continue
            out[fl[ix["gene_id"]]] = dict(ref=fl[ix["ref"]], alt=fl[ix["alt"]],
                                          maf=float(fl[ix["maf"]]) if fl[ix["maf"]] else float("nan"))
    return out

def noise_expect(rows):
    
    exp = 0.0
    var = 0.0
    for r in rows:
        bb, bt = r["b_blood"], r["b_tissue"]
        if bb == 0 or bt == 0:
            continue
        u = r["z_tissue"] * abs(bt / bb)
        p = 1 - norm.cdf(u)
        exp += p
        var += p * (1 - p)
    return exp, math.sqrt(var)

def organ_metrics(o, rows, leads):
    out = []
    N = len(rows)
    disc = [r for r in rows if r["disc"]]
    discq = [r for r in disc if r["q"] == r["q"] and r["q"] < 0.05]
    out.append(("n_genes", N))
    out.append(("n_disc", len(disc)))
    out.append(("frac_disc", len(disc) / max(N, 1)))
    out.append(("n_disc_q", len(discq)))
    out.append(("frac_disc_q", len(discq) / max(N, 1)))

    pal = [r for r in rows if r["ensg"] in leads and is_pal(leads[r["ensg"]]["ref"], leads[r["ensg"]]["alt"])]
    nonpal = [r for r in rows if r["ensg"] in leads and not is_pal(leads[r["ensg"]]["ref"], leads[r["ensg"]]["alt"])]
    out.append(("n_pal", len(pal)))
    out.append(("frac_pal", len(pal) / max(N, 1)))
    out.append(("disc_rate_pal", np.mean([r["disc"] for r in pal]) if pal else float("nan")))
    out.append(("disc_rate_nonpal", np.mean([r["disc"] for r in nonpal]) if nonpal else float("nan")))
    out.append(("discq_rate_pal", np.mean([r["disc"] and r["q"] < 0.05 for r in pal]) if pal else float("nan")))
    out.append(("discq_rate_nonpal", np.mean([r["disc"] and r["q"] < 0.05 for r in nonpal]) if nonpal else float("nan")))

    tpm = np.array([r["tpm"] for r in rows if r["tpm"] == r["tpm"]])
    if len(tpm):
        q1, q2 = np.percentile(tpm, [25, 75])
        lo = [r for r in rows if r["tpm"] == r["tpm"] and r["tpm"] <= q1]
        hi = [r for r in rows if r["tpm"] == r["tpm"] and r["tpm"] >= q2]
        out.append(("tpm_median_all", float(np.median(tpm))))
        out.append(("tpm_median_disc", float(np.median([r["tpm"] for r in disc if r["tpm"] == r["tpm"]])) if disc else float("nan")))
        out.append(("disc_rate_tpm_bottom_quart", np.mean([r["disc"] for r in lo]) if lo else float("nan")))
        out.append(("disc_rate_tpm_top_quart", np.mean([r["disc"] for r in hi]) if hi else float("nan")))
        out.append(("discq_rate_tpm_bottom_quart", np.mean([r["disc"] and r["q"] < 0.05 for r in lo]) if lo else float("nan")))

    ribo = [r for r in rows if is_ribo(r["gene"])]
    out.append(("n_ribo", len(ribo)))
    out.append(("disc_rate_ribo", np.mean([r["disc"] for r in ribo]) if ribo else float("nan")))
    out.append(("share_ribo_in_discq", (sum(1 for r in discq if is_ribo(r["gene"])) / max(len(discq), 1))))

    strong = [r for r in rows if r["z_blood"] >= 10]
    weak = [r for r in rows if r["z_blood"] < 10]
    out.append(("n_zblood_ge10", len(strong)))
    out.append(("disc_rate_zblood_ge10", np.mean([r["disc"] for r in strong]) if strong else float("nan")))
    out.append(("disc_rate_zblood_lt10", np.mean([r["disc"] for r in weak]) if weak else float("nan")))

    maf = np.array([leads[r["ensg"]]["maf"] for r in rows
                    if r["ensg"] in leads and leads[r["ensg"]]["maf"] == leads[r["ensg"]]["maf"]])
    if len(maf):
        out.append(("maf_min", float(maf.min())))
        out.append(("maf_p01", float(np.percentile(maf, 1))))
        out.append(("maf_median", float(np.median(maf))))

    exp, sd = noise_expect(rows)
    out.append(("noise_exp_disc", exp))
    out.append(("noise_exp_disc_sd", sd))
    out.append(("obs_over_exp_disc", len(disc) / exp if exp else float("nan")))
    exp_s, sd_s = noise_expect(strong) if strong else (float("nan"), float("nan"))
    out.append(("noise_exp_disc_zblood_ge10", exp_s))
    return out

def main():
    data = {}
    all_rows = []
    for o in ORGANS:
        rows = load_step3(o)
        if rows is None:
            print(f"[skip] {o}: step3 缺失", flush=True)
            continue
        leads = load_leads(o)
        data[o] = dict(rows=rows, leads=leads)
        for m, v in organ_metrics(o, rows, leads):
            all_rows.append((o, m, v))
        print(f"[done] {o}: n={len(rows):,}", flush=True)

    po = os.path.join(RES, "audit_organ_checks.tsv")
    with open(po, "w", encoding="utf-8") as f:
        f.write("organ\tmetric\tvalue\n")
        for o, m, v in all_rows:
            f.write(f"{o}\t{m}\t{v:.6g}\n" if isinstance(v, float) else f"{o}\t{m}\t{v}\n")
    print(f"[saved] {po}")

    mp = os.path.join(RES, "step5_discordance_matrix.tsv")
    uni = []
    if os.path.exists(mp):
        with open(mp, encoding="utf-8") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(hdr)}
            for line in f:
                fl = line.rstrip("\n").split("\t")
                try:
                    n_sig = int(fl[ix["n_disc_sig"]])
                    n_pair = int(fl[ix["n_pair"]])
                except Exception:
                    continue
                if n_sig >= 3 and n_pair >= 3:
                    uni.append((fl[ix["ensg"]], fl[ix["gene"]]))
    pu = os.path.join(RES, "audit_universal_genes.tsv")
    with open(pu, "w", encoding="utf-8") as f:
        f.write("ensg\tgene\torgan\trsid\ttpm\tz_blood\tz_tissue\tq_diff\tpalindromic\tsame_lead_as_blood\n")
        for ensg, gene in sorted(uni, key=lambda x: x[1]):
            print(f"\n== {gene} ({ensg}) ==")
            for o in ORGANS:
                if o not in data:
                    continue
                r = next((x for x in data[o]["rows"] if x["ensg"] == ensg), None)
                if r is None:
                    continue
                rf = data[o]["leads"].get(ensg)
                pal = is_pal(rf["ref"], rf["alt"]) if rf else ""
                f.write(f"{ensg}\t{gene}\t{o}\t{r['rsid']}\t{r['tpm']:.4g}\t{r['z_blood']:.3g}\t"
                        f"{r['z_tissue']:.3g}\t{r['q']:.3g}\t{pal}\t\n")
                print(f"   {o:<10} rsid={r['rsid']:<12} tpm={r['tpm']:>7.2f} z_blood={r['z_blood']:>7.1f} "
                      f"z_tissue={r['z_tissue']:>5.2f} q={r['q']:.2g} pal={pal}")
    print(f"\n[saved] {pu}  universal_genes={len(uni)}")

if __name__ == "__main__":
    main()

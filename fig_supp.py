# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

from _palette import *  # noqa: F401,F403

RES = _paths.RES
OUT = _paths.FIG_SUPP
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 9.2,
    "font.weight": "bold",
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.0,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 8.6,
    "axes.linewidth": 1.0,
    "axes.edgecolor": PAL["ink_soft"],
    "text.color": PAL["ink"],
    "axes.labelcolor": PAL["ink"],
    "xtick.color": PAL["ink"],
    "ytick.color": PAL["ink"],
    "legend.frameon": False,
    "figure.dpi": 120,
    "figure.constrained_layout.w_pad": 0.02,
    "figure.constrained_layout.h_pad": 0.02,
    "figure.constrained_layout.wspace": 0.02,
    "figure.constrained_layout.hspace": 0.02,
})

TWINS = []

def rd(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def gv(r, k):
    try:
        return float(r[k])
    except Exception:
        return None

def is_disc(r, key="sign_disc"):
    return str(r.get(key, "")).strip().lower() in ("true", "1", "yes")

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def is_pal(a, b):
    return {str(a).upper(), str(b).upper()} in ({"A", "T"}, {"C", "G"})

def is_dark(hex_color, threshold=150):
    c = hex_color.lstrip("#")
    r, g, b = int(c[0:2], 16), int(c[2:4], 16), int(c[4:6], 16)
    return (0.299 * r + 0.587 * g + 0.114 * b) < threshold

def on_bar(hex_color):
    return "white" if is_dark(hex_color) else PAL["ink"]

def panel(ax, letter):
    
    from matplotlib.transforms import offset_copy
    trans = offset_copy(ax.transAxes, fig=ax.figure, x=-13, y=0, units="points")
    ax.text(0.0, 1.14, letter, transform=trans, fontsize=16.0,
            fontweight="heavy", va="bottom", ha="left", color=PAL["ink"])

def tidy(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def title(ax, text):
    ax.set_title(text, color=PAL["ink"], pad=3, fontweight="bold")

def ref_left(ax, y, text, color=RULE):
    
    ax.text(-0.02, y, text, transform=ax.get_yaxis_transform(), ha="right",
            va="center", fontsize=9.4, color=color, clip_on=False)

def ref_right(ax, y, text, color=RULE):
    
    ax.text(1.02, y, text, transform=ax.get_yaxis_transform(), ha="left",
            va="center", fontsize=9.4, color=color, clip_on=False)

def legend_below(ax, ncol=2, y=-0.16):
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol,
              handlelength=1.6, columnspacing=1.4)

def pct_fmt(v, _):
    return f"{v*100:.0f}%"

def new_2panel(figsize):
    fig = plt.figure(figsize=figsize, constrained_layout=True)
    gs = fig.add_gridspec(1, 2)
    return fig, fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])

def new_3panel(figsize, ratio=(1.0, 1.02)):
    fig = plt.figure(figsize=figsize, constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=list(ratio))
    return (fig, fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]),
            fig.add_subplot(gs[1, :]))

def save(fig, name, exclude=()):
    base = os.path.join(OUT, name)
    fig.savefig(base + ".png", dpi=300, bbox_inches="tight",
                pad_inches=0.03, facecolor="white")
    fig.savefig(base + ".svg", bbox_inches="tight",
                pad_inches=0.03, facecolor="white")
    fig.savefig(base + ".pdf", bbox_inches="tight",
                pad_inches=0.03, facecolor="white")
    fig.savefig(base + ".eps", bbox_inches="tight",
                pad_inches=0.03, facecolor="white")
    plt.close(fig)
    print("[saved]", base + ".png/.svg/.pdf/.eps", flush=True)

def load_organ_rows(organ):
    
    lead = {}
    lp = os.path.join(RES, f"gtexv10_{organ}_leads.tsv")
    if os.path.exists(lp):
        for r in rd(lp):
            lead[r["gene_id"]] = r
    rows = []
    for r in rd(os.path.join(RES, f"step3_{organ}_mr.tsv")):
        lf = lead.get(r["ensg"])
        r["_maf"] = gv(lf, "maf") if lf else None
        r["_pal"] = is_pal(lf["ref"], lf["alt"]) if lf else None
        rows.append(r)
    return rows

def rate(rows):
    n = len(rows)
    d = sum(1 for r in rows if is_disc(r))
    return n, d, (d / n if n else float("nan"))

def draw_S1(axa, axb, axc, letters=("a", "b", "c"), legend_loc="below"):
    
    audit = rd(os.path.join(RES, "steiger_extra_audit.tsv"))
    bins = [r for r in audit if r["module"] == "nsnps_bin"]
    labs = [r["group"] for r in bins]
    vals = [gv(r, "value1") for r in bins]
    ns = [int(float(r["n"])) for r in bins]
    x = np.arange(len(bins))
    axa.bar(x, vals, color=WASH, width=0.62, edgecolor="white", linewidth=1.0)
    axa.axhline(0.5, color=RULE, lw=1.2, ls="--", zorder=4,
                label="random-variant null = 0.50")
    axa.set_xticks(x)
    def _binlab(s):
        lo, hi = s.split("-")
        return f"\u2265{int(lo):,}" if float(hi) >= 1e9 else f"{int(lo):,}\u2013{int(hi):,}"
    axa.set_xticklabels([_binlab(l) for l in labs], fontsize=8.7)
    axa.set_ylim(0, 0.62)
    axa.set_xlabel("Shared variants in cis window (quartile bins)")
    axa.set_ylabel("Discordance rate")
    for xi, v, n in zip(x, vals, ns):
        axa.text(xi, v - 0.035, f"{v:.3f}\nn={n}", ha="center", va="top", fontsize=8.7)
    if legend_loc == "inside":
        axa.legend(loc="upper right", ncol=1, handlelength=1.2, fontsize=8.2)
    else:
        legend_below(axa, ncol=1, y=-0.26)
    tidy(axa)
    title(axa, "No dependence on cis-window size")
    panel(axa, letters[0])

    pooled = []
    for o in ORGANS:
        pooled += load_organ_rows(o)
    dims = ["Blood eQTL\n|z| ≥ 10", "Tissue eQTL\n|z| ≥ 10",
            "MAF\n≥ 0.05", "Non-palindromic\nSNP"]
    pass_rows, fail_rows = [], []
    for i in range(4):
        p, f = [], []
        for r in pooled:
            if i == 0:
                v = gv(r, "z_blood")
                if v is None:
                    continue
                (p if v >= 10 else f).append(r)
            elif i == 1:
                v = gv(r, "z_tissue")
                if v is None:
                    continue
                (p if v >= 10 else f).append(r)
            elif i == 2:
                v = r["_maf"]
                if v is None:
                    continue
                (p if v >= 0.05 else f).append(r)
            else:
                v = r["_pal"]
                if v is None:
                    continue
                (f if v else p).append(r)
        pass_rows.append(p)
        fail_rows.append(f)
    pv = [rate(g)[2] for g in pass_rows]
    fv = [rate(g)[2] for g in fail_rows]
    pn = [rate(g)[0] for g in pass_rows]
    fn = [rate(g)[0] for g in fail_rows]
    x = np.arange(4)
    axb.bar(x - 0.235, pv, width=0.34, color=C_SAME, edgecolor="white",
            linewidth=1.0, label="retained")
    axb.bar(x + 0.235, fv, width=0.34, color=C_GRAY, edgecolor="white",
            linewidth=1.0, label="removed")
    axb.set_xticks(x)
    axb.set_xticklabels(dims, fontsize=8.7)
    axb.set_ylim(0, max(pv + fv) * 1.45)
    axb.set_ylabel("Discordance rate")
    axb.legend(loc="upper right", ncol=1, handlelength=1.0)
    for xi, a, b, na, nb in zip(x, pv, fv, pn, fn):
        axb.text(xi - 0.235, a + 0.006, f"{a*100:.1f}%", rotation=90,
                 ha="center", va="bottom", fontsize=8.7)
        axb.text(xi + 0.235, b + 0.006, f"{b*100:.1f}%", rotation=90,
                 ha="center", va="bottom", fontsize=8.7)
    tidy(axb)
    title(axb, "Signal strength drives discordance")
    panel(axb, letters[1])

    for key, col, lab, mk in (("z_blood", C_SAME, "Blood-side |z|", "o"),
                              ("z_tissue", C_DIFF, "Tissue-side |z|", "s")):
        sel = [(abs(gv(r, key)), is_disc(r)) for r in pooled if gv(r, key) is not None]
        sel.sort(key=lambda t: t[0])
        k = len(sel) // 10
        xs, ys = [], []
        for i in range(10):
            part = sel[i * k:(i + 1) * k] if i < 9 else sel[9 * k:]
            if not part:
                continue
            xs.append(i + 1)
            ys.append(sum(1 for v, d in part if d) / len(part))
        axc.plot(xs, ys, color=col, marker=mk, markersize=4.4, lw=1.5,
                 markeredgecolor="white", markeredgewidth=1.0, label=lab, zorder=3)
    axc.set_xticks(range(1, 11))
    axc.set_xlabel("Decile of instrument strength (pooled across four organs)")
    axc.set_ylabel("Discordance rate")
    axc.yaxis.set_major_formatter(FuncFormatter(pct_fmt))
    axc.set_ylim(0, max(ys) * 1.30)
    if legend_loc == "inside":
        axc.legend(loc="upper right", ncol=2, handlelength=1.2, fontsize=8.2)
    else:
        legend_below(axc, ncol=2, y=-0.14)
    tidy(axc)
    title(axc, "Discordance decreases monotonically with instrument strength")
    panel(axc, letters[2])

    print("[S1] pass/fail", [(round(a, 4), round(b, 4)) for a, b in zip(pv, fv)])

def figS1():
    fig, axa, axb, axc = new_3panel((7.09, 5.54), ratio=(1.0, 1.02))
    draw_S1(axa, axb, axc)
    save(fig, "figS1_confounder_audit")

def figS2():
    fig, axa, axb = new_2panel((7.09, 3.07))
    audit = rd(os.path.join(RES, "steiger_extra_audit.tsv"))
    st = [r for r in audit if r["module"] == "steiger"]

    x = np.arange(len(ORGANS))
    disc, conc = [], []
    for o in ORGANS:
        d = next(r for r in st if r["organ"] == o and r["group"] == "disc")
        c = next(r for r in st if r["organ"] == o and r["group"] == "concordant")
        disc.append(gv(d, "value1"))
        conc.append(gv(c, "value1"))
    axa.bar(x - 0.19, disc, width=0.36, color=C_DIFF, edgecolor="white",
            linewidth=1.0, label="Discordant")
    axa.bar(x + 0.19, conc, width=0.36, color=C_SAME, edgecolor="white",
            linewidth=1.0, label="Concordant")
    axa.axhline(0.5, color=RULE, lw=1.2, ls="--", zorder=4,
                label="chance = 50%")
    axa.set_xticks(x)
    axa.set_xticklabels(ORG_LABELS)
    axa.set_ylim(0, 1.28)
    axa.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axa.set_ylabel("Steiger direction-test pass rate")
    legend_below(axa, ncol=3, y=-0.15)
    for xi, a, b in zip(x, disc, conc):
        axa.text(xi - 0.19, a + 0.02, f"{a*100:.0f}%", ha="center", va="bottom", fontsize=8.7)
        axa.text(xi + 0.19, b + 0.02, f"{b*100:.0f}%", ha="center", va="bottom", fontsize=8.7)
    tidy(axa)
    title(axa, "Instrument explains expression better than outcome")
    panel(axa, "a")

    lim = (3e-7, 3e-1)
    axb.plot(list(lim), list(lim), color=PAL["rule"], lw=1.0, ls="--", zorder=1,
             label="r²(expression) = r²(outcome)")
    for o in ORGANS:
        for grp, mk, col in (("disc", "o", C_DIFF), ("concordant", "s", C_SAME)):
            rr = next(r for r in st if r["organ"] == o and r["group"] == grp)
            axb.scatter(gv(rr, "value3"), gv(rr, "value2"), s=34, marker=mk,
                        facecolor=col, edgecolor="white", linewidth=1.0,
                        zorder=3 + (0 if grp == "disc" else 1))
    axb.set_xscale("log")
    axb.set_yscale("log")
    axb.tick_params(which="major", labelsize=7.5)
    axb.set_xlim(lim)
    axb.set_ylim(lim)
    axb.set_xlabel("Median r² of instrument → outcome (eGFR)")
    axb.set_ylabel("Median r² of instrument → expression")
    legend_below(axb, ncol=2, y=-0.15)
    tidy(axb)
    title(axb, "All eight organ × stratum medians sit above the identity")
    panel(axb, "b")
    save(fig, "figS2_steiger_direction")

def figS3():
    fig, axa, axb = new_2panel((7.09, 3.07))

    colon = rd(os.path.join(RES, "celltype_enrichment_colon.tsv"))
    gl = next(r for r in colon if r["cell_type"] == "__gene_length__")
    nt, nc, mt, mc = int(gl["topN"]), int(gl["n_target_in_top"]), \
        float(gl["expected"]), float(gl["fold"])
    x = np.arange(2)
    axa.bar(x, [mt, mc], width=0.5, color=[C_DIFF, C_GRAY],
            edgecolor="white", linewidth=1.0)
    axa.set_xticks(x)
    axa.set_xticklabels([f"Discordant gene set\n(n={nt})",
                         f"Background\n(n={nc})"], fontsize=8.7)
    axa.set_ylabel("Median annotated feature length")
    axa.set_ylim(0, max(mt, mc) * 1.32)
    for xi, v in zip(x, [mt, mc]):
        axa.text(xi, v + max(mt, mc) * 0.03, f"{v:.0f}", ha="center",
                 va="bottom", fontsize=8.7)
    axa.text(0.5, max(mt, mc) * 1.16, f"ratio = {mt/mc:.2f}  (no length bias)",
             ha="center", va="bottom", fontsize=8.7, color=PAL["ink"])
    tidy(axa)
    title(axa, "Colon: gene length is matched")
    panel(axa, "a")

    eso = rd(os.path.join(RES, "celltype_enrichment_v2_esophagus.tsv"))
    rows = [r for r in eso if r["cell_type"] in ("__gene_length__", "__tau_specificity__")]
    labs, aucs, ps = [], [], []
    for key, lab in (("__gene_length__", "Gene length"),
                     ("__tau_specificity__", "Expression\nspecificity (tau)")):
        r = next(r for r in rows if r["cell_type"] == key)
        labs.append(lab)
        aucs.append(gv(r, "auc"))
        ps.append(gv(r, "p_value"))
    x = np.arange(2)
    axb.bar(x, aucs, width=0.46, color=[C_GRAY, C_SAME],
            edgecolor="white", linewidth=1.0)
    axb.axhline(0.5, color=PAL["rule"], lw=1.0, ls="--", zorder=4)
    ref_right(axb, 0.5, "AUROC = 0.5 (no signal)", color=PAL["rule"])
    axb.set_xticks(x)
    axb.set_xticklabels(labs, fontsize=8.7)
    axb.set_ylim(0, 1.0)
    axb.set_ylabel("AUROC (target vs background)")
    for xi, v, p in zip(x, aucs, ps):
        axb.text(xi, v + 0.02, f"{v:.3f}\np = {p:.1e}", ha="center",
                 va="bottom", fontsize=8.7)
    tidy(axb)
    title(axb, "Esophagus: specificity, not length")
    panel(axb, "b")
    print("[S3] colon length medians", mt, mc, "esophagus auc", aucs)
    save(fig, "figS3_length_specificity")

def figS4():
    fig, axa, axb = new_2panel((7.09, 3.07))

    kd = rd(os.path.join(RES, "coloc_out", "kidney_eqtl_vs_sqtl.tsv"))
    n_h4 = sum(1 for r in kd if (gv(r, "PP.H4") or 0) >= 0.8)
    n_h3 = sum(1 for r in kd if (gv(r, "PP.H3") or 0) >= 0.8)
    n_other = len(kd) - n_h4 - n_h3
    vals = [n_h4, n_h3, n_other]
    labs = ["Shared variant\n(PP.H4 ≥ 0.8)", "Distinct variant\n(PP.H3 ≥ 0.8)",
            "Unresolved"]
    cols = [C_SAME, C_DIFF, C_GRAY]
    x = np.arange(3)
    axa.bar(x, vals, width=0.55, color=cols, edgecolor="white", linewidth=1.0)
    axa.set_xticks(x)
    axa.set_xticklabels(labs, fontsize=8.7)
    axa.set_ylabel("Genes (of %d tested)" % len(kd))
    axa.set_ylim(0, max(vals) * 1.35)
    for xi, v in zip(x, vals):
        axa.text(xi, v + max(vals) * 0.035, str(v), ha="center", va="bottom", fontsize=8.7)
    tidy(axa)
    title(axa, "Kidney eQTL ↔ sQTL colocalisation")
    panel(axa, "a")

    pts = []
    for o in ORGANS:
        p = os.path.join(RES, "coloc_out", f"{o}_eqtl_vs_sqtl.tsv")
        if not os.path.exists(p):
            continue
        rows = rd(p)
        if not rows:
            continue
        h3 = sum(1 for r in rows if (gv(r, "PP.H3") or 0) >= 0.8)
        pts.append((o, len(rows), h3 / len(rows)))
    for o, n, frac in pts:
        axb.scatter(n, frac, s=52, color=ORGC[o], edgecolor="white",
                    linewidth=1.0, zorder=3)
    axb.axhline(0.5, color=PAL["rule"], lw=1.0, ls="--", zorder=1)
    ref_right(axb, 0.5, "H3 (distinct variant) dominance", color=PAL["rule"])
    axb.set_xscale("log")
    axb.set_xlim(40, 6000)
    axb.tick_params(axis="x", which="major", labelsize=7.5)
    axb.set_ylim(0.2, 0.68)
    axb.set_xlabel("Genes tested (log scale)")
    axb.set_ylabel("Fraction with PP.H3 ≥ 0.8")
    lab_pos = {"kidney": (62, 0.305, "left", "bottom"),
               "colon": (1850, 0.435, "left", "center"),
               "atrium": (1850, 0.548, "left", "center"),
               "esophagus": (2150, 0.628, "right", "center")}
    for o, n, frac in pts:
        px, py, ha, va = lab_pos[o]
        axb.text(px, py, f"{ORG_LABEL[o]}\nn={n}", fontsize=8.7,
                 color=ORGTXT[o], ha=ha, va=va)
    tidy(axb)
    title(axb, "Direction consistent, kidney underpowered")
    panel(axb, "b")
    print("[S4] scatters", [(o, n, round(f, 3)) for o, n, f in pts],
          "kidney H4/H3/other", n_h4, n_h3, n_other)
    save(fig, "figS4_kidney_cross_qtl")

def figS5():
    fig, axa, axb = new_2panel((7.09, 3.03))

    colon = [r for r in rd(os.path.join(RES, "celltype_enrichment_colon.tsv"))
             if r["cell_type"] != "__gene_length__"]
    labs = [r["cell_type"] for r in colon]
    folds = [gv(r, "fold") for r in colon]
    y = np.arange(len(labs))
    axa.barh(y, folds, height=0.55, color=WASH, edgecolor="white", linewidth=1.0)
    axa.set_yticks(y)
    axa.set_yticklabels([l if len(l) <= 22 else l[:21] + "…" for l in labs], fontsize=8.7)
    axa.invert_yaxis()
    axa.set_xlim(0, 1.0)
    axa.set_xlabel("Enrichment fold (target genes in top-500 cells)")
    for yi, r in zip(y, colon):
        axa.text(0.02, yi, f"{int(float(r['n_target_in_top']))}/{500} hits",
                 va="center", ha="left", fontsize=8.7, color=PAL["ink"])
    tidy(axa)
    title(axa, "Colon: no cell-type enrichment")
    panel(axa, "a")

    p = os.path.join(RES, "enrich_control_esophagus.tsv")
    if os.path.exists(p):
        rows = [r for r in rd(p) if r["cell_type"] != "__overall_expression__"]
        labs = [r["cell_type"] for r in rows]
        raw = [gv(r, "auc_raw") for r in rows]
        adj = [gv(r, "auc_adjusted") for r in rows]
        y = np.arange(len(labs))
        for yi, a, b in zip(y, raw, adj):
            axb.plot([a, b], [yi, yi], color=PAL["neutral"], lw=1.4, zorder=1)
        axb.scatter(raw, y, s=42, color=C_DIFF, edgecolor="white", linewidth=1.0,
                    zorder=3, label="Cell-type score")
        axb.scatter(adj, y, s=42, color=C_SAME, edgecolor="white", linewidth=1.0,
                    zorder=3, label="After removing global expression")
        axb.axvline(0.5, color=PAL["rule"], lw=1.0, ls="--", zorder=2)
        axb.set_yticks(y)
        axb.set_yticklabels([l if len(l) <= 24 else l[:23] + "…" for l in labs], fontsize=8.7)
        axb.invert_yaxis()
        axb.set_xlim(0.35, 0.92)
        axb.set_xlabel("AUROC (H3 gene set vs background)")
        legend_below(axb, ncol=1, y=-0.20)
        for yi, a, b in zip(y, raw, adj):
            axb.text(max(a, b) + 0.012, yi, f"{a:.2f} → {b:.2f}", va="center",
                     ha="left", fontsize=8.7)
        tidy(axb)
        title(axb, "Esophagus: signal lost after adjustment")
    else:
        axb.text(0.5, 0.5, "enrich_control_esophagus.tsv not available",
                 ha="center", va="center", transform=axb.transAxes)
    panel(axb, "b")
    save(fig, "figS5_celltype_negative_control")

def figS6():
    fig, axa, axb, axc = new_3panel((7.09, 5.54), ratio=(1.0, 1.02))

    summ = rd(os.path.join(RES, "E7_summary.tsv"))

    x = np.arange(len(ORGANS))
    a_all, a_non = [], []
    for o in ORGANS:
        ra = next(r for r in summ if r["organ"] == o and r["snp_set"] == "all")
        rn = next(r for r in summ if r["organ"] == o and r["snp_set"] == "non_palindromic")
        a_all.append(gv(ra, "sign_disagree_rate"))
        a_non.append(gv(rn, "sign_disagree_rate"))
    axa.hlines(x, a_all, a_non, color=PAL["rule"], lw=1.2, zorder=1)
    axa.scatter(a_all, x, s=40, color=C_GRAY, edgecolor="white", linewidth=1.0,
                zorder=3, label="All instruments")
    axa.scatter(a_non, x, s=40, color=C_SAME, edgecolor="white", linewidth=1.0,
                zorder=3, label="Non-palindromic only")
    axa.set_yticks(x)
    axa.set_yticklabels(ORG_LABELS)
    axa.invert_yaxis()
    axa.set_xlim(0, 0.215)
    axa.xaxis.set_major_formatter(FuncFormatter(pct_fmt))
    axa.set_xlabel("Sign disagreement rate")
    legend_below(axa, ncol=2, y=-0.24)
    for yi, a, b in zip(x, a_all, a_non):
        axa.text(max(a, b) + 0.006, yi, f"{a*100:.2f}% \u2192 {b*100:.2f}%",
                 ha="left", va="center", fontsize=8.7)
    tidy(axa)
    title(axa, "Palindromic SNPs are not driving the result")
    panel(axa, "a")

    det = rd(os.path.join(RES, "E7_metabolite_MR.tsv"))
    uniq = {}
    for r in det:
        k = (r["organ"], r["gene"], r["rsid"])
        if k not in uniq:
            uniq[k] = r
    u = list(uniq.values())
    n_uniq = len(u)
    d_uniq = sum(1 for r in u if is_disc(r, "sign_disagree"))
    rb = [r for r in det if is_disc(r, "sig_blood") and is_disc(r, "sig_tissue")]
    d_rb = sum(1 for r in rb if is_disc(r, "sign_disagree"))
    gen = {}
    for r in rb:
        gen.setdefault((r["organ"], r["gene"]), r)
    g = list(gen.values())
    d_g = sum(1 for r in g if is_disc(r, "sign_disagree"))
    vals = [d_uniq / n_uniq, d_rb / len(rb), d_g / len(g)]
    labs = [f"All instrument pairs\n(unique, n={n_uniq:,})",
            f"Both arms significant\n(row level, n={len(rb):,})",
            f"Both arms significant\n(gene level, n={len(g):,})"]
    cols = C_SAME
    x = np.arange(3)
    axb.bar(x, vals, width=0.55, color=cols, edgecolor="white", linewidth=1.0)
    axb.set_xticks(x)
    axb.set_xticklabels(labs, fontsize=8.7)
    axb.set_ylim(0, max(vals) * 1.55)
    axb.set_ylabel("Sign disagreement rate")
    for xi, v in zip(x, vals):
        axb.text(xi, v + max(vals) * 0.04, f"{v*100:.2f}%", ha="center",
                 va="bottom", fontsize=8.7)
    axb.text(0.5, 0.93, "spread 12.9–13.2%: denominator-invariant\n"
                        "(the single-instrument MR identity)",
             transform=axb.transAxes, ha="center", va="top", fontsize=8.7,
             color=PAL["ink"])
    tidy(axb)
    title(axb, "Discordance does not depend on the denominator")
    panel(axb, "b")

    med, q1, q3 = [], [], []
    for o in ORGANS:
        r = next(r for r in summ if r["organ"] == o and r["snp_set"] == "all")
        med.append(gv(r, "ratio_median"))
        q1.append(gv(r, "ratio_q1"))
        q3.append(gv(r, "ratio_q3"))
    x = np.arange(4)
    axc.axhline(1.0, color=PAL["rule"], lw=1.0, ls="--", zorder=1)
    axc.text(0.03, 0.985, "dashed: equal effect size", fontsize=8.7,
             color=PAL["rule"], transform=axc.transAxes, ha="left", va="top")
    axc.errorbar(x, med, yerr=[np.array(med) - np.array(q1),
                               np.array(q3) - np.array(med)],
                 fmt="o", color=C_DIFF, ecolor=C_GRAY, elinewidth=1.4,
                 capsize=4, markersize=6.0, markeredgecolor="white",
                 markeredgewidth=1.0, zorder=3)
    axc.set_xticks(x)
    axc.set_xticklabels(ORG_LABELS)
    axc.set_xlim(-0.5, 3.5)
    axc.set_ylim(0, 1.9)
    axc.set_ylabel("Tissue / blood effect-size ratio\n(median, IQR)")
    for xi, m, a, b in zip(x, med, q1, q3):
        axc.text(xi, b + 0.06, f"median {m:.2f}", ha="center", va="bottom", fontsize=8.7)
    tidy(axc)
    title(axc, "Effect size is systematically attenuated in tissue")
    panel(axc, "c")
    print("[S6] pooled denominators unique/bothRow/bothGene",
          n_uniq, d_uniq, len(rb), d_rb, len(g), d_g,
          "rates", [round(v, 5) for v in vals])
    save(fig, "figS6_e7_sensitivity")

def figS7():
    fig, axa, axb = new_2panel((7.09, 3.03))

    qc = rd(os.path.join(RES, "QC_report.tsv"))
    cov = [r for r in qc if r["check"] == "coverage"]
    order = {o: i for i, o in enumerate(ORGANS)}
    cov.sort(key=lambda r: order[r["scope"].split(":")[0]])
    matched, unmatched, pcts = [], [], []
    for r in cov:
        a, b = r["value"].split("/")
        matched.append(int(a))
        unmatched.append(int(b) - int(a))
        pcts.append(float(r["unit"].split("=")[1]))
    x = np.arange(len(cov))
    axa.bar(x, matched, width=0.6, color=C_SAME, edgecolor="white",
            linewidth=1.0, label="Matched in eQTLGen cis set")
    axa.bar(x, unmatched, width=0.6, bottom=matched, color=C_GRAY,
            edgecolor="white", linewidth=1.0, label="Not available (unmatched)")
    axa.set_xticks(x)
    axa.set_xticklabels(ORG_LABELS)
    axa.set_ylim(0, 10400)
    axa.set_ylabel("GTEx eGenes")
    axa.legend(loc="upper left", ncol=1, handlelength=1.2)
    for xi, m, u, p in zip(x, matched, unmatched, pcts):
        axa.text(xi, m + u + 200, f"{p*100:.1f}%", ha="center", va="bottom", fontsize=7.8)
        axa.text(xi, m / 2, f"{m:,}", ha="center", va="center", fontsize=7.8,
                 color=on_bar(C_SAME))
    tidy(axa)
    title(axa, "Analysable GTEx eGenes (43\u201344%)")
    panel(axa, "a")

    ra = rd(os.path.join(RES, "reliability_assessment.tsv"))
    labs = [r["layer"] for r in ra]
    conf = [r["confidence"] for r in ra]
    y = np.arange(len(labs))
    cols = [C_SAME if c == "High" else C_DIFF for c in conf]
    axb.barh(y, [1.0] * len(labs), height=0.85, color=cols,
             edgecolor="white", linewidth=1.0)
    axb.set_yticks(y)
    axb.set_yticklabels([l.replace("_", " ") for l in labs], fontsize=8.7)
    axb.invert_yaxis()
    axb.set_xlim(0, 1.0)
    axb.set_xticks([])
    axb.set_xlabel("Assessed confidence tier")
    for yi, c in zip(y, conf):
        axb.text(0.015, yi, c, va="center", ha="left", fontsize=7.8,
                 color=on_bar(C_SAME if c == "High" else C_DIFF))
    tidy(axb)
    title(axb, "Evidence-layer confidence (E2–E8)")
    panel(axb, "b")
    print("[S7] coverage", list(zip(matched, unmatched, pcts)), "confidence", conf)
    save(fig, "figS7_coverage_confidence")

def draw_S8(axa, axb, letters=("a", "b")):
    
    summ = rd(os.path.join(RES, "organ_pair_coloc_summary.tsv"))
    test = rd(os.path.join(RES, "organ_pair_coloc_test.tsv"))

    def pooled(layer, grp):
        
        rows = [r for r in summ if r["layer"] == layer and r["grp"] == grp]
        n = sum(int(float(r["n"])) for r in rows)
        v = sum(gv(r, "pct_H3") for r in rows) / len(rows)
        return n, v

    layers = [("organ-organ", "Organ–organ\n(6 pairs)"),
              ("blood-tissue(rand)", "Blood–tissue\n(random, 4 pairs)"),
              ("blood-tissue(enriched)", "Blood–tissue\n(enriched)")]
    same_v, diff_v, same_n, diff_n = [], [], [], []
    for key, _ in layers:
        n1, v1 = pooled(key, "同lead")
        n2, v2 = pooled(key, "异lead")
        same_v.append(v1); diff_v.append(v2)
        same_n.append(n1); diff_n.append(n2)

    x = np.arange(len(layers))
    axa.bar(x - 0.19, same_v, width=0.36, color=C_SAME, edgecolor="white",
            linewidth=1.0, label="Same lead")
    axa.bar(x + 0.19, diff_v, width=0.36, color=C_DIFF, edgecolor="white",
            linewidth=1.0, label="Different lead")
    axa.set_xticks(x)
    axa.set_xticklabels([l for _, l in layers], fontsize=7.0)
    axa.set_ylim(0, 0.80)
    axa.set_yticks([0, 0.2, 0.4, 0.6])
    axa.yaxis.set_major_formatter(FuncFormatter(pct_fmt))
    axa.set_ylabel("PP.H3-dominant genes")
    legend_below(axa, ncol=2, y=-0.30)
    for xi, a, b, nb in zip(x, same_v, diff_v, diff_n):
        axa.text(xi - 0.19, a + 0.012, f"{a*100:.1f}%", ha="center",
                 va="bottom", fontsize=8.7)
        axa.text(xi + 0.19, b + 0.012, f"{b*100:.1f}%", ha="center",
                 va="bottom", fontsize=7.8)
        axa.text(xi + 0.19, b / 2, f"{nb}", ha="center", va="center",
                 fontsize=7.8, color=on_bar(C_DIFF))
    tidy(axa)
    axa.set_title("Blood\u2013tissue diverges", color=PAL["ink"], pad=3,
                  fontweight="bold", fontsize=9.8)
    panel(axa, letters[0])

    def pair_label(tag):
        u, v = tag.split("_vs_")
        f = lambda s: s.replace("_", " ").capitalize()
        return f"{f(u)}–{f(v)}"

    order = ([r for r in summ if r["layer"] == "organ-organ" and r["grp"] == "异lead"]
             + [r for r in summ if r["layer"] == "blood-tissue(rand)" and r["grp"] == "异lead"])
    y = np.arange(len(order))
    for yi, r in zip(y, order):
        is_oo = r["layer"] == "organ-organ"
        col = C_GRAY if is_oo else C_DIFF
        v = gv(r, "pct_H3")
        axb.scatter(v, yi, s=46, color=col, edgecolor="white",
                    linewidth=1.0, zorder=3)
        axb.text(v - 0.011 if is_oo else v + 0.011, yi, f"{100*v:.1f}",
                 va="center", ha="right" if is_oo else "left",
                 fontsize=8.7, color=PAL["ink"])
    m_oo = float(test[0]["organ_organ"])
    m_bt = float(test[0]["blood_tissue"])
    p_one = float(test[0]["p_one_sided"])
    axb.axvline(m_oo, color=C_GRAY, lw=1.4, ls="--", zorder=1,
                label=f"Organ–organ pooled = {100*m_oo:.1f}%")
    axb.axvline(m_bt, color=C_DIFF, lw=1.4, ls="--", zorder=1,
                label=f"Blood–tissue pooled = {100*m_bt:.1f}%")
    axb.set_yticks(y)
    axb.set_yticklabels([pair_label(r["pair"]) for r in order], fontsize=7.6)
    axb.invert_yaxis()
    axb.set_ylim(10.9, -0.55)
    axb.set_xlim(0.16, 0.60)
    axb.xaxis.set_major_formatter(FuncFormatter(pct_fmt))
    axb.set_xlabel(f"Different-lead PP.H3 dominance\n(pair-level exact p = {p_one:.4f})",
                   fontsize=8.2)
    axb.text(0.30, 10.40, "kidney: n = 103 (power-limited)", ha="left",
             va="center", fontsize=7.6, color=PAL["ink"])
    legend_below(axb, ncol=2, y=-0.34)
    tidy(axb)
    axb.set_title("All pairs replicate except kidney", color=PAL["ink"], pad=3,
                  fontweight="bold", fontsize=9.8)
    panel(axb, letters[1])
    print("[S8] same-lead", [round(v, 4) for v in same_v],
          "diff-lead", [round(v, 4) for v in diff_v], "p", p_one)

def figS8():
    fig, axa, axb = new_2panel((7.09, 2.94))
    draw_S8(axa, axb)
    save(fig, "figS8_organ_pair_coloc")

if __name__ == "__main__":
    figS1()
    figS2()
    figS3()
    figS4()
    figS5()
    figS6()
    figS7()
    figS8()
    print("ALL SUPP FIGURES DONE")

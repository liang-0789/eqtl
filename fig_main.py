# -*- coding: utf-8 -*-

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths

import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np

from _palette import *  # noqa: F401,F403
import fig_supp  # noqa: E402  panel-drawing code shared with the supplement

RES = _paths.RES
OUT = _paths.FIG_MAIN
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

def new_3panel(figsize, ratio=(1.0, 1.02)):
    
    fig = plt.figure(figsize=figsize, constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=list(ratio))
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])
    axc = fig.add_subplot(gs[1, :])
    return fig, axa, axb, axc

def composition_bar(ax, frac_diff, n_diff, n_same):
    
    frac_same = 100.0 - frac_diff
    total = n_diff + n_same
    ax.barh([0], [frac_diff], height=0.34, color=C_DIFF, edgecolor="white",
            linewidth=1.0, zorder=2)
    ax.barh([0], [frac_same], left=[frac_diff], height=0.34, color=C_SAME,
            edgecolor="white", linewidth=1.0, zorder=2)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.52, 0.62)
    ax.set_yticks([])
    ax.set_xlabel("Share of discordant genes (%)")
    ax.text(frac_diff / 2, 0, f"Different lead\n{n_diff:,} ({frac_diff:.1f}%)",
            ha="center", va="center", fontsize=8.6, color="white",
            fontweight="bold", zorder=3)
    lead_x = 100 - frac_same / 2
    ax.plot([lead_x, lead_x], [0.18, 0.30], color=C_SAME, lw=0.8, zorder=1)
    ax.text(100, 0.34, f"Same lead {n_same:,} ({frac_same:.1f}%)", ha="right",
            va="bottom", fontsize=8.6, color=C_SAME)
    ax.text(0, -0.40, f"n = {total:,} discordant genes", ha="left", va="center",
            fontsize=8.6, color=PAL["ink_muted"])
    ax.spines["left"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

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
    print("[saved]", base + ".png")
    print("[saved]", base + ".svg")
    print("[saved]", base + ".pdf")
    print("[saved]", base + ".eps")

def fig01():
    fig, axa, axb, axc = new_3panel((7.09, 6.55), ratio=(1.0, 1.55))

    labels = ["Kidney", "Colon", "Esophagus", "Atrium", "GTEx\nblood", "eQTLGen"]
    vals = [103, 418, 614, 459, 800, 31684]
    colors = [ORGC["kidney"], ORGC["colon"], ORGC["esophagus"], ORGC["atrium"],
              C_GRAY, C_ACCENT]
    x = np.arange(len(vals))
    floor = 50.0
    axa.vlines(x, floor, vals, colors=colors, linewidth=1.2, zorder=2)
    axa.scatter(x, vals, s=40, c=colors, edgecolors="white", linewidths=1.0,
                zorder=3)
    axa.set_yscale("log")
    axa.set_ylim(floor, 150000)
    axa.tick_params(axis="y", which="major", labelsize=7.5)
    axa.set_xticks(x)
    axa.set_xticklabels(labels)
    axa.set_ylabel("Sample size (log scale)")
    for i, (xi, v) in enumerate(zip(x, vals)):
        if i == len(vals) - 1:
            axa.text(xi - 0.06, v * 1.3, f"{v:,}", ha="right", va="bottom",
                     fontsize=8.6)
        else:
            axa.text(xi, v * 1.3, f"{v:,}", ha="center", va="bottom", fontsize=8.6)
    tidy(axa)
    title(axa, "Discovery cohorts")
    panel(axa, "a")

    egene = [1059, 7032, 8921, 7083]
    disc = [5.26, 12.22, 14.69, 13.87]
    x = np.arange(4)
    axb.bar(x, egene, color=[ORGC[o] for o in ORGANS], width=0.62,
            edgecolor="white", linewidth=1.0, zorder=2)
    axb.set_xticks(x)
    axb.set_xticklabels([f"{ORG_LABEL[o]}\n{d:.1f}%" for o, d in zip(ORGANS, disc)])
    axb.set_ylabel("eGenes (count)")
    axb.set_ylim(0, 10500)
    for xi, v in zip(x, egene):
        axb.text(xi, v + 260, f"{v:,}", ha="center", va="bottom", fontsize=8.6)
    axb2 = axb.twinx()
    TWINS.append(axb2)
    axb2.plot(x, disc, color=PAL["ink"], marker="o", markersize=4.6,
              lw=1.6, zorder=5, markeredgecolor="white", markeredgewidth=1.0)
    axb2.set_ylabel("Discordance rate (%)")
    axb2.set_ylim(0, 22)
    axb2.spines["top"].set_visible(False)
    axb2.spines["right"].set_color(PAL["ink_soft"])
    tidy(axb)
    title(axb, "eGene burden vs. discordance gradient")
    panel(axb, "b")

    axc.axis("off")
    axc.set_xlim(0, 1)
    axc.set_ylim(0, 1)
    cards = [
        ("E1", "Data quality", "103 – 31,684 donors"),
        ("E2", "Cross-organ consistency", "5.3 – 14.7% discordant"),
        ("E3", "Mechanistic decomposition", "2.6% vs 13.4%"),
        ("E4", "Colocalization", "H3 27.9% vs 45.6%"),
        ("E5", "Cross-cohort contrast", "97.6% concordant"),
        ("E6", "Cross-QTL type", "H3 48 – 58%, no link"),
        ("E7", "MR instrument validity", "median |β| ratio 0.70"),
        ("E8", "Robustness", "90.6 – 97.5%, 25 criteria"),
        ("E9", "Limitations", "LD panel 11/22 chr"),
    ]
    w, h = 0.30, 0.28
    centers = [(0.17 + 0.33 * c, 0.83 - 0.33 * r)
               for r, seq in enumerate([[0, 1, 2], [2, 1, 0], [0, 1, 2]])
               for c in seq]
    for i, (cx, cy) in enumerate(centers):
        code, name, take = cards[i]
        axc.add_patch(FancyBboxPatch(
            (cx - w / 2, cy - h / 2), w, h,
            boxstyle="round,pad=0.006,rounding_size=0.02",
            facecolor=PAL["wash_fill"], edgecolor=PAL["wash_edge"], linewidth=1.0, zorder=2))
        axc.text(cx - w / 2 + 0.012, cy + 0.096, code, ha="left", va="center",
                 fontsize=8.9, fontweight="bold", color=PAL["signal_dk"], zorder=4)
        axc.text(cx - w / 2 + 0.055, cy + 0.096, name, ha="left", va="center",
                 fontsize=7.8, color=PAL["ink_soft"], zorder=4)
        axc.text(cx, cy - 0.108, take, ha="center", va="center",
                 fontsize=7.2, color=PAL["ink_muted"], zorder=4)

        iax = axc.inset_axes([cx - 0.118, cy - 0.052, 0.236, 0.086])
        iax.set_facecolor("none")
        iax.set_xticks([])
        iax.set_yticks([])
        for sp in iax.spines.values():
            sp.set_visible(False)

        if i == 0:
            iax.scatter(np.arange(6), [103, 418, 614, 459, 800, 31684], s=9,
                        c=[ORGC[o] for o in ORGANS] + [C_GRAY, C_ACCENT],
                        linewidths=0, zorder=3)
            iax.set_yscale("log")
            iax.set_ylim(60, 100000)
            iax.set_xlim(-0.6, 5.6)
            iax.set_yticks([])
            iax.set_xticks([])
        elif i == 1:
            iax.bar(np.arange(4), [5.26, 12.22, 14.69, 13.87], width=0.62,
                    color=[ORGC[o] for o in ORGANS], linewidth=0, zorder=3)
            iax.set_ylim(0, 17)
            iax.set_xlim(-0.6, 3.6)
        elif i == 2:
            iax.bar([0, 1], [2.6, 13.4], width=0.52,
                    color=[C_SAME, C_DIFF], linewidth=0, zorder=3)
            iax.set_ylim(0, 15.5)
            iax.set_xlim(-0.6, 1.6)
        elif i == 3:
            iax.bar([0, 1], [27.9, 45.6], width=0.52,
                    color=[PAL["ramp_mid"], PAL["signal_dk"]], linewidth=0, zorder=3)
            iax.set_ylim(0, 53)
            iax.set_xlim(-0.6, 1.6)
        elif i == 4:
            iax.barh([0], [97.6], height=0.42, color=PAL["signal"],
                     linewidth=0, zorder=3)
            iax.set_xlim(0, 100)
            iax.set_ylim(-0.55, 0.55)
        elif i == 5:
            iax.bar(np.arange(3), [48.1, 58.1, 51.0], width=0.58,
                    color=[ORGC["colon"], ORGC["esophagus"], ORGC["atrium"]],
                    linewidth=0, zorder=3)
            iax.set_ylim(0, 65)
            iax.set_xlim(-0.6, 2.6)
        elif i == 6:
            iax.axvline(1.0, color=PAL["ink_muted"], lw=0.5,
                        ls=(0, (2, 2)), zorder=2)
            iax.errorbar([0.698], [0], xerr=[[0.314], [0.464]], fmt="o", ms=3.0,
                         color=PAL["signal_dk"], ecolor=PAL["ink_soft"],
                         elinewidth=0.7, capsize=1.8, zorder=3)
            iax.set_xlim(0.2, 1.35)
            iax.set_ylim(-0.55, 0.55)
        elif i == 7:
            iax.barh([0], [6.9], left=[90.6], height=0.38,
                     color=PAL["signal"], linewidth=0, zorder=3)
            iax.set_xlim(85, 100)
            iax.set_ylim(-0.55, 0.55)
        else:
            iax.barh([0], [11], height=0.38, color=PAL["ramp_mid"],
                     linewidth=0, zorder=3)
            iax.barh([0], [11], left=[11], height=0.38, color=PAL["wash_fill"],
                     edgecolor=PAL["wash_edge"], linewidth=0.6, zorder=2)
            iax.set_xlim(0, 22)
            iax.set_ylim(-0.55, 0.55)

    def arrow(p1, p2):
        axc.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>",
                                      mutation_scale=7, lw=1.0,
                                      color=PAL["ink_muted"], zorder=1,
                                      shrinkA=0, shrinkB=0))

    for i in range(len(cards) - 1):
        (x1, y1), (x2, y2) = centers[i], centers[i + 1]
        if abs(y1 - y2) < 1e-9:
            step = 1.0 if x2 > x1 else -1.0
            arrow((x1 + step * w / 2, y1), (x2 - step * w / 2, y2))
        else:
            arrow((x1, y1 - h / 2), (x2, y2 + h / 2))
    title(axc, "Nine-layer evidence chain")
    panel(axc, "c")

    save(fig, "fig01_design", exclude=TWINS)

def fig02():
    rows = rd(os.path.join(RES, "tier_filter_discordance.tsv"))
    allmap = {}
    for r in rows:
        if r["organ"] == "ALL":
            allmap[r["tier"]] = float(r["disc_rate"]) * 100
    tiers = ["F0", "F1", "F2", "F3", "F4"]
    tvals = [allmap[t] for t in tiers]
    same_f4 = next(float(r["disc_rate"]) * 100 for r in rows
                   if r["organ"] == "ALL_F4" and r["tier"] == "\u540clead")
    diff_f4 = next(float(r["disc_rate"]) * 100 for r in rows
                   if r["organ"] == "ALL_F4" and r["tier"] == "\u5f02lead")

    fig = plt.figure(figsize=(7.09, 5.45), constrained_layout=True)
    gs = fig.add_gridspec(2, 2)
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])
    axc = fig.add_subplot(gs[1, 0])
    axd = fig.add_subplot(gs[1, 1])

    disc = [5.26, 12.22, 14.69, 13.87]
    n = [456, 3127, 3935, 3043]
    x = np.arange(4)
    cols = [ORGC[o] for o in ORGANS]
    axa.bar(x, disc, color=cols, width=0.62, edgecolor="white", linewidth=1.0)
    axa.set_xticks(x)
    axa.set_xticklabels(ORG_LABELS)
    axa.set_ylabel("Discordance rate (%)")
    axa.set_ylim(0, 18)
    for xi, v, nn, c in zip(x, disc, n, cols):
        axa.text(xi, v + 0.30, f"{v:.2f}%", ha="center", va="bottom", fontsize=7.8)
        axa.text(xi, v / 2, f"n={nn:,}", ha="center", va="center",
                 fontsize=7.8, color=on_bar(c), fontweight="bold")
    tidy(axa)
    title(axa, "Cross-organ discordance rate")
    panel(axa, "a")

    xs = np.arange(len(tiers))
    axb.bar(xs, tvals, color=PAL["wash"], width=0.6, edgecolor="white",
            linewidth=1.0)
    axb.plot(xs, tvals, color=PAL["signal_dk"], marker="o", markersize=4.8,
             lw=1.6, markeredgecolor="white", markeredgewidth=1.0)
    axb.set_xticks(xs)
    axb.set_xticklabels(tiers)
    axb.set_xlabel("Cumulative confidence tier")
    axb.set_ylabel("Discordance rate (%)")
    axb.set_ylim(0, 16)
    for i, (xi, v) in enumerate(zip(xs, tvals)):
        dy = 0.7
        if i + 1 < len(tvals) and abs(v - tvals[i + 1]) < 1.2:
            dy = 1.8
        if xi == xs[-1]:
            axb.text(xi - 0.06, v + dy, f"{v:.2f}%", ha="right", va="bottom",
                     fontsize=8.6)
        else:
            axb.text(xi + 0.06, v + dy, f"{v:.2f}%", ha="left", va="bottom",
                     fontsize=8.6)
    tidy(axb)
    title(axb, "Pooled four organs across tiers")
    panel(axb, "b")

    w = 0.34
    xs = np.arange(2)
    v_same = [2.6, same_f4]
    v_diff = [13.4, diff_f4]
    axc.bar(xs - w / 2, v_same, w, color=C_SAME, edgecolor="white", linewidth=1.0)
    axc.bar(xs + w / 2, v_diff, w, color=C_DIFF, edgecolor="white", linewidth=1.0)
    anno_same = ["31 / 1195", "8 / 524"]
    anno_diff = ["796 / 5938", "119 / 1551"]
    for xi, a, b_, c_ in zip(xs, v_same, v_diff, [0, 1]):
        axc.text(xi - w / 2, a + 0.30, f"{a:.2f}%", ha="center", va="bottom",
                 fontsize=8.6)
        axc.text(xi + w / 2, b_ + 0.30, f"{b_:.2f}%", ha="center", va="bottom",
                 fontsize=7.8)
        axc.text(xi - w / 2, a / 2, anno_same[c_], ha="center", va="center",
                 fontsize=7.8, color=on_bar(C_SAME), fontweight="bold")
        axc.text(xi + w / 2, b_ / 2, anno_diff[c_], ha="center", va="center",
                 fontsize=7.8, color=on_bar(C_DIFF), fontweight="bold")
    axc.set_xticks(xs)
    axc.set_xticklabels(["F0: all genes", "F4: strict"])
    axc.set_ylabel("Discordance rate (%)")
    axc.set_yticks([0, 2, 4, 6, 8, 10, 12, 14, 16, 18])
    axc.set_ylim(0, 18)
    axc.legend([plt.Rectangle((0, 0), 1, 1, color=C_SAME),
                plt.Rectangle((0, 0), 1, 1, color=C_DIFF)],
               ["Same lead", "Different lead"], loc="upper left", ncol=1,
               handlelength=1.0, borderaxespad=0.2)
    tidy(axc)
    title(axc, "Lead-defined stratification")
    panel(axc, "c")

    for i, (frac, nd, ns) in enumerate([(100.0 * 796 / 827, 796, 31),
                                        (100.0 * 119 / 127, 119, 8)]):
        y = 1 - i
        axd.barh(y, frac, height=0.30, color=C_DIFF, edgecolor="white",
                 linewidth=1.0, zorder=2)
        axd.barh(y, 100.0 - frac, left=frac, height=0.30, color=C_SAME,
                 edgecolor="white", linewidth=1.0, zorder=2)
        axd.text(frac / 2, y, f"{nd:,} different lead ({frac:.1f}%)",
                 ha="center", va="center", fontsize=8.6, color="white",
                 fontweight="bold", zorder=3)
        lead_x = 100 - (100.0 - frac) / 2
        axd.plot([lead_x, lead_x], [y + 0.16, y + 0.30], color=C_SAME,
                 lw=0.8, zorder=1)
        axd.text(100, y + 0.33, f"Same lead {ns} ({100.0 - frac:.1f}%)",
                 ha="right", va="bottom", fontsize=8.6, color=C_SAME)
    axd.set_xlim(0, 100)
    axd.set_ylim(-0.40, 1.70)
    axd.set_yticks([0, 1])
    axd.set_yticklabels(["F4: strict", "F0: all genes"])
    axd.set_xlabel("Share of discordant genes (%)")
    tidy(axd)
    title(axd, "Source of discordant genes")
    panel(axd, "d")

    save(fig, "fig02_decomposition")

def fig04():
    
    crosstab = rd(os.path.join(RES, "lead_ld_coloc_crosstab.tsv"))
    contrast = rd(os.path.join(RES, "fullset_layer_contrast.tsv"))
    susie = rd(os.path.join(RES, "susie_coloc_summary_rescue.tsv"))

    LAYERS = ["organ-organ", "blood-tissue(rand)", "blood-tissue(enriched)"]
    LAY_LAB = {"organ-organ": "Organ\u2013organ",
               "blood-tissue(rand)": "Blood\u2013tissue\n(random)",
               "blood-tissue(enriched)": "Blood\u2013tissue\n(enriched)"}
    BINS = ["<0.1", "0.1-0.5", ">=0.5"]
    BIN_LAB = {"<0.1": "r\u00b2 < 0.1", "0.1-0.5": "r\u00b2 0.1\u20130.5",
               ">=0.5": "r\u00b2 \u2265 0.5"}
    BIN_COL = {"<0.1": PAL["ramp_dark"], "0.1-0.5": PAL["ramp_mid"], ">=0.5": PAL["ramp_light"]}

    h3 = {}
    for r in crosstab:
        if r["ld_bin"] != "ALL" and r["layer"] in LAYERS:
            h3[(r["layer"], r["ld_bin"])] = float(r["pct_H3"]) * 100

    fig = plt.figure(figsize=(7.09, 8.70), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.02, 1.18])
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])
    axc = fig.add_subplot(gs[1, :])
    axd = fig.add_subplot(gs[2, 0])
    axe = fig.add_subplot(gs[2, 1])

    x = np.arange(len(LAYERS))
    w = 0.26
    for k, b in enumerate(BINS):
        off = (k - 1) * w
        vals = [h3[(L, b)] for L in LAYERS]
        axa.bar(x + off, vals, w, label=BIN_LAB[b], color=BIN_COL[b],
                edgecolor="white", linewidth=1.0)
        for xi, v in zip(x + off, vals):
            axa.text(xi, v + 1.6, f"{v:.0f}", ha="center", va="bottom",
                     fontsize=8.6)
    axa.set_xticks(x)
    axa.set_xticklabels([LAY_LAB[L] for L in LAYERS])
    axa.tick_params(axis="x", labelsize=7.6)
    axa.set_ylabel("H3-dominant fraction (%)")
    axa.set_ylim(0, 140)
    axa.set_yticks([0, 20, 40, 60, 80, 100])
    axa.legend(loc="upper center", ncol=3, title="lead-pair LD",
               title_fontsize=8.2, fontsize=8.2, columnspacing=1.0,
               handlelength=1.2, borderaxespad=0.2)
    tidy(axa)
    title(axa, "H3 rises as lead-pair LD falls")
    panel(axa, "a")

    abf, sus = {}, {}
    for r in contrast:
        if r["subset"] == "ALL":
            abf[r["layer"]] = float(r["abf_H3_class"]) * 100
            sus[r["layer"]] = float(r["susie_H3_class"]) * 100
    va = [abf[L] for L in LAYERS]
    vs = [sus[L] for L in LAYERS]
    w2 = 0.34
    axb.bar(x - w2 / 2, va, w2, label="coloc.abf", color=PAL["ramp_mid"],
            edgecolor="white", linewidth=1.0)
    axb.bar(x + w2 / 2, vs, w2, label="coloc.susie", color=PAL["signal_dk"],
            edgecolor="white", linewidth=1.0)
    for i in range(len(LAYERS)):
        a_, b_ = float(va[i]), float(vs[i])
        if abs(a_ - b_) < 5.0:
            off_a, off_b = (5.0, 1.0) if a_ >= b_ else (1.0, 5.0)
        else:
            off_a = off_b = 1.0
        axb.text(x[i] - w2 / 2, a_ + off_a, f"{a_:.1f}", ha="center",
                 va="bottom", fontsize=8.6)
        axb.text(x[i] + w2 / 2, b_ + off_b, f"{b_:.1f}", ha="center",
                 va="bottom", fontsize=8.6)
    axb.set_xticks(x)
    axb.set_xticklabels([LAY_LAB[L] for L in LAYERS])
    axb.tick_params(axis="x", labelsize=7.6)
    axb.set_ylabel("H3-dominant fraction (%)")
    axb.set_ylim(0, 140)
    axb.set_yticks([0, 20, 40, 60, 80, 100])
    axb.legend(loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2,
               fontsize=8.0, handlelength=1.2, columnspacing=1.0,
               borderaxespad=0.0)
    tidy(axb)
    title(axb, "Tier contrast is method-invariant")
    panel(axb, "b")

    organ_rows = {r["unit"]: r for r in
                  rd(os.path.join(RES, "per_organ_sameframe.tsv"))
                  if r["level"] == "organ"}
    OLAB = {"kidney": "Kidney", "colon": "Colon", "esophagus": "Esophagus",
            "atrium": "Atrium"}
    ORGAN_O = ["kidney", "colon", "esophagus", "atrium"]
    ins = axb.inset_axes([0.26, 0.60, 0.44, 0.36])
    for i, o in enumerate(ORGAN_O):
        r = organ_rows[o]
        y0 = float(r["oo_abf_H3_class"]) * 100
        y1 = float(r["abf_H3_class"]) * 100
        ins.plot([y0, y1], [i, i], color=PAL["ink_muted"], lw=0.8, zorder=1)
        ins.plot(y0, i, "o", ms=3.4, color=PAL["ramp_mid"], zorder=3,
                 markeredgecolor=PAL["ink"], markeredgewidth=0.45)
        ins.plot(y1, i, "o", ms=3.4, color=PAL["signal_dk"], zorder=3,
                 markeredgecolor=PAL["ink"], markeredgewidth=0.45)
        ins.text(y1 + 1.4, i, "+%0.1f" % (y1 - y0), ha="left", va="center",
                 fontsize=6.8, color=PAL["ink"])
    ins.set_yticks(range(len(ORGAN_O)))
    ins.set_yticklabels([OLAB[o] for o in ORGAN_O], fontsize=6.8)
    ins.invert_yaxis()
    ins.set_xlim(14, 82)
    ins.set_ylim(3.55, -0.55)
    ins.set_xticks([20, 30, 40, 50])
    ins.tick_params(axis="both", labelsize=5.4, length=2, pad=1)
    ins.set_xlabel("H3-dominant fraction (%)", fontsize=6.8, labelpad=1.0)
    ins.set_title("per-organ layer gap (pp)", fontsize=7.2, pad=2.0)
    for sp in ("top", "right"):
        ins.spines[sp].set_visible(False)

    tg = next(r for r in susie
              if r["group"].startswith("target") and r["layer"] == "ALL")
    ct = next(r for r in susie
              if r["group"].startswith("control") and r["layer"] == "ALL")
    t_h3, t_h4 = int(tg["susie_H3"]), int(tg["susie_H4"])
    c_h3, c_h4 = int(ct["susie_H3"]), int(ct["susie_H4"])
    t_n, c_n = t_h3 + t_h4, c_h3 + c_h4
    h3p = [100 * t_h3 / t_n, 100 * c_h3 / c_n]
    h4p = [100 * t_h4 / t_n, 100 * c_h4 / c_n]
    nums = [(t_h3, t_h4, t_n), (c_h3, c_h4, c_n)]
    xs = np.arange(2)
    axc.bar(xs, h3p, 0.42, color=C_DIFF, edgecolor="white",
            linewidth=1.0)
    axc.bar(xs, h4p, 0.42, bottom=h3p, color=C_SAME,
            edgecolor="white", linewidth=1.0)
    for xi, (a, b, n) in zip(xs, nums):
        if h3p[xi] >= 12:
            axc.text(xi, h3p[xi] / 2, f"H3\n{100 * a / n:.1f}%", ha="center",
                     va="center", fontsize=8.6, color="white", fontweight="bold")
        else:
            axc.text(xi, h3p[xi] + 3.0, f"H3 {100 * a / n:.1f}%", ha="center",
                     va="bottom", fontsize=8.6, color="white")
        axc.text(xi, h3p[xi] + h4p[xi] / 2, f"H4\n{100 * b / n:.1f}%",
                 ha="center", va="center", fontsize=8.6, color="white",
                 fontweight="bold")
        axc.text(xi, 103, f"n = {n:,}", ha="center", va="bottom",
                 fontsize=8.6, color=PAL["ink_muted"])
    axc.set_xticks(xs)
    axc.set_xticklabels(["Target\n(H3 at r\u00b2 < 0.1)",
                         "Negative control\n(H4 at r\u00b2 \u2265 0.5)"])
    axc.set_xlim(-0.45, 1.45)
    axc.set_ylabel("Share of classifiable loci (%)")
    axc.set_ylim(0, 114)
    axc.set_yticks([0, 20, 40, 60, 80, 100])
    tidy(axc)
    title(axc, "coloc.susie cross-validation (H3 vs H4)")
    panel(axc, "c")

    fig_supp.draw_S8(axd, axe, letters=("d", "e"))

    save(fig, "fig04_coloc")

def fig05():
    ctrl = rd(os.path.join(RES, "mr_benchmark_controls.tsv"))
    cmap = {r["organ"]: r for r in ctrl}
    swap = {(r["block"], r["organ"]): r
            for r in rd(os.path.join(RES, "crosscohort_blood_swap.tsv"))}
    a3 = swap[("A3_eQTLGen_vs_GTExblood", "blood(all genes)")]

    fig, axa, axb, axc = new_3panel((7.09, 5.38))

    labels = ["Overall", "Non-palindromic", "Palindromic"]
    vals = [float(a3["concordance_pct"]),
            float(a3["concordance_nonpal_pct"]),
            float(a3["concordance_pal_pct"])]
    y = np.arange(3)[::-1]
    axa.hlines(y, 0, 100, color=PAL["box_edge"], lw=1.0, zorder=1)
    axa.scatter(vals, y, s=46, c=PAL["signal"], edgecolors="white",
                linewidths=1.0, zorder=3)
    axa.set_yticks(y)
    axa.set_yticklabels(labels)
    axa.set_ylim(-0.6, 2.6)
    axa.set_xlim(0, 100)
    axa.set_xlabel("Concordant allele sign (%)")
    for yi, v in zip(y, vals):
        axa.text(v, yi + 0.22, f"{v:.1f}%", ha="right", va="bottom",
                 fontsize=8.6, color=PAL["signal_dk"], fontweight="bold")
    tidy(axa)
    title(axa, "eQTLGen vs. GTEx blood")
    panel(axa, "a")

    gtex_blood = [float(swap[("A4_GTExblood_arm_ratio", o)]["discordance_pct"])
                  for o in ORGANS]
    eqtlgen = [float(swap[("A4_eQTLGen_arm", o)]["discordance_pct"])
               for o in ORGANS]
    x = np.arange(4)
    w = 0.38
    axb.bar(x - w / 2, gtex_blood, w, label="GTEx blood arm", color=C_GRAY,
            edgecolor="white", linewidth=1.0)
    axb.bar(x + w / 2, eqtlgen, w, label="eQTLGen arm", color=C_ACCENT,
            edgecolor="white", linewidth=1.0)
    axb.set_xticks(x)
    axb.set_xticklabels(ORG_LABELS)
    axb.set_ylabel("Discordance rate (%)")
    axb.set_ylim(0, 4.0)
    for xi, v in zip(x - w / 2, gtex_blood):
        axb.text(xi, v + 0.06, f"{v:.1f}", ha="center", va="bottom", fontsize=8.6)
    for xi, v in zip(x + w / 2, eqtlgen):
        axb.text(xi, v + 0.06, f"{v:.1f}", ha="center", va="bottom", fontsize=8.6)
    axb.legend(loc="upper left", ncol=2)
    tidy(axb)
    title(axb, "Blood-arm swap benchmark")
    panel(axb, "b")

    x = np.arange(4)
    perm = [float(cmap[o]["perm_null_mean"]) * 100 for o in ORGANS]
    perm_sd = [float(cmap[o]["perm_null_sd"]) * 100 for o in ORGANS]
    rand = [float(cmap[o]["disc_at_random_variant"]) * 100 for o in ORGANS]
    lead = [float(cmap[o]["disc_at_lead"]) * 100 for o in ORGANS]
    w = 0.26
    axc.bar(x - w, lead, w, label="At lead", color=PAL["signal_dk"],
            edgecolor="white", linewidth=1.0)
    axc.bar(x, rand, w, label="Random non-lead variant", color=PAL["signal"],
            edgecolor="white", linewidth=1.0)
    axc.bar(x + w, perm, w, label="Permutation null", color=PAL["neutral"],
            edgecolor="white", linewidth=1.0,
            yerr=perm_sd,
            error_kw=dict(color=PAL["ink_muted"], ecolor=PAL["ink_muted"],
                          lw=1.0, capsize=2.5))
    axc.axhline(50, color=PAL["rule"], ls=":", lw=1.0)
    axc.set_xticks(x)
    axc.set_xticklabels(ORG_LABELS)
    axc.set_ylabel("Discordance rate (%)")
    axc.set_ylim(0, 62)
    axc.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    tidy(axc)
    title(axc, "MR benchmark controls")
    panel(axc, "c")

    save(fig, "fig03_controls")

def fig06():
    fig = plt.figure(figsize=(7.09, 3.10), constrained_layout=True)
    gs = fig.add_gridspec(1, 2)
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])

    n_genes = [59, 1593, 2271, 1589]
    h4 = [50.8, 35.0, 28.3, 33.5]
    h3 = [28.8, 48.1, 58.1, 51.0]
    x = np.arange(4)
    w = 0.38
    axa.bar(x - w / 2, h4, w, label="H4 \u2265 0.8", color=PAL["same"],
            edgecolor="white", linewidth=1.0)
    axa.bar(x + w / 2, h3, w, label="H3 \u2265 0.8", color=PAL["diff"],
            edgecolor="white", linewidth=1.0)
    axa.set_xticks(x)
    axa.set_xticklabels([f"{ORG_LABEL[o]}\n(n={n:,})"
                         for o, n in zip(ORGANS, n_genes)], fontsize=8.6)
    axa.set_ylabel("Gene fraction (%)")
    axa.set_ylim(0, 72)
    for xi, v in zip(x - w / 2, h4):
        axa.text(xi, v + 0.8, f"{v:.1f}", ha="center", va="bottom", fontsize=8.6)
    for xi, v in zip(x + w / 2, h3):
        axa.text(xi, v + 0.8, f"{v:.1f}", ha="center", va="bottom", fontsize=8.6)
    axa.legend(loc="upper right", ncol=1)
    tidy(axa)
    title(axa, "eQTL vs. sQTL colocalization")
    panel(axa, "a")

    labs = ["Colon", "Esophagus", "Atrium"]
    ors = [0.96, 1.22, 0.97]
    ps = [0.912, 0.27, 0.92]
    x = np.arange(3)
    base = 1.0
    axb.bar(x, np.array(ors) - base, bottom=base, width=0.5,
            color=[ORGC["colon"], ORGC["esophagus"], ORGC["atrium"]],
            edgecolor="white", linewidth=1.0)
    axb.axhline(base, color=PAL["rule"], ls="--", lw=1.0)
    axb.set_xticks(x)
    axb.set_xticklabels(labs)
    axb.set_ylabel("Odds ratio")
    axb.set_ylim(0.80, 1.42)
    axb.set_yticks([0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4])
    for xi, o, p in zip(x, ors, ps):
        above = o > base
        axb.text(xi, o + (0.03 if above else -0.03),
                 f"OR = {o:.2f}\np = {p:g}", ha="center",
                 va="bottom" if above else "top", fontsize=8.6)
    axb.text(-0.34, 1.03, "OR = 1", ha="left", va="bottom",
             fontsize=8.6, color=PAL["ink_muted"])
    tidy(axb)
    title(axb, "Layer-independence test (null result)")
    panel(axb, "b")

    save(fig, "fig06_eqtl_sqtl")

def fig07():
    summ = rd(os.path.join(RES, "E7_summary.tsv"))
    detail = rd(os.path.join(RES, "E7_metabolite_MR.tsv"))

    def istrue(v):
        return str(v).strip().lower() in ("true", "1", "yes")

    rate = {}
    for r in summ:
        if r["metabolite"] == "indoxyl_sulfate" and r["snp_set"] == "all":
            rate[r["organ"]] = float(r["sign_disagree_rate"]) * 100

    ratios = np.array([float(r["ratio"]) for r in detail
                       if r["ratio"] not in ("", "NA", "nan") and float(r["ratio"]) > 0])
    logr = np.log10(ratios)

    n_all = len(detail)
    n_dis_all = sum(1 for r in detail if istrue(r["sign_disagree"]))
    both = [r for r in detail if istrue(r["sig_blood"]) and istrue(r["sig_tissue"])]
    n_both = len(both)
    n_disc = sum(1 for r in both if istrue(r["sign_disagree"]))
    seen = set()
    g_both = g_disc = 0
    for r in detail:
        if not (istrue(r["sig_blood"]) and istrue(r["sig_tissue"])):
            continue
        k = (r["organ"], r["gene"])
        if k in seen:
            continue
        seen.add(k)
        g_both += 1
        if istrue(r["sign_disagree"]):
            g_disc += 1

    fig, axa, axb, axc = new_3panel((7.09, 5.10), ratio=(1.0, 0.70))

    x = np.arange(4)
    vals = [rate[o] for o in ORGANS]
    cols = [ORGC[o] for o in ORGANS]
    axa.bar(x, vals, color=cols, width=0.6, edgecolor="white", linewidth=1.0)
    axa.axhline(13.16, color=PAL["rule"], ls="--", lw=1.2,
                label="Pooled = 13.16%")
    axa.set_xticks(x)
    axa.set_xticklabels(ORG_LABELS)
    axa.set_ylabel("Sign discordance rate (%)")
    axa.set_ylim(0, 17)
    for xi, v, c in zip(x, vals, cols):
        axa.text(xi, v / 2, f"{v:.2f}%", ha="center", va="center", fontsize=7.8,
                 color=on_bar(c), fontweight="bold")
    axa.legend(loc="upper left", ncol=1)
    tidy(axa)
    title(axa, "Sign discordance rate by organ")
    panel(axa, "a")

    axb.hist(logr, bins=60, color=PAL["wash"], edgecolor=PAL["wash"], linewidth=1.0)
    med, q1, q3 = 0.698, 0.384, 1.162
    for v in (q1, q3):
        axb.axvline(np.log10(v), color=PAL["rule"], ls=":", lw=1.0)
    axb.axvline(np.log10(med), color=C_ACCENT, ls="-", lw=1.3)
    axb.set_xlabel("log10(tissue \u03b2 / blood \u03b2),  ratio of absolute effects")
    axb.set_ylabel("Count (variant-gene pairs)")
    axb.text(0.97, 0.95,
             f"median ratio = {med:.3f}\nIQR = [{q1:.3f}, {q3:.3f}]",
             transform=axb.transAxes, ha="right", va="top", fontsize=8.6,
             bbox=dict(boxstyle="round,pad=0.35", fc=PAL["box_fill"], ec=PAL["box_edge"]))
    tidy(axb)
    title(axb, "Effect-size ratio distribution")
    panel(axb, "b")

    nums = [n_dis_all, n_disc, g_disc]
    dens = [n_all, n_both, g_both]
    pct = [100 * nums[i] / dens[i] for i in range(3)]
    labels = [f"All pairs\nn = {dens[0]:,}", f"Row-level\nn = {dens[1]:,}",
              f"Gene-level\nn = {dens[2]:,}"]
    x = np.arange(3)
    axc.axhline(pct[0], color=PAL["rule"], ls="--", lw=1.0,
                label=f"Pooled = {pct[0]:.2f}%")
    axc.scatter(x, pct, s=52, c=PAL["signal"], edgecolors="white",
                linewidths=1.0, zorder=3)
    for xi, p in zip(x, pct):
        axc.text(xi, p + 0.60, f"{p:.2f}%", ha="center", va="bottom",
                 fontsize=8.6)
    axc.set_xticks(x)
    axc.set_xticklabels(labels)
    axc.set_ylabel("Sign discordance rate (%)")
    axc.set_ylim(0, 17)
    axc.legend(loc="lower left", ncol=1)
    tidy(axc)
    title(axc, "Stable across denominators")
    panel(axc, "c")

    save(fig, "fig07_metabolite_mr")
    print("  panel c:",
          f"all {n_dis_all}/{n_all}={pct[0]:.2f}% |",
          f"row {n_disc}/{n_both}={pct[1]:.2f}% |",
          f"gene {g_disc}/{g_both}={pct[2]:.2f}%")

def fig08():
    
    aud = rd(os.path.join(RES, "measure_audit.tsv"))

    def rec(key):
        for r in aud:
            if r["audit"] == key:
                return r
        raise KeyError(key)

    fig = plt.figure(figsize=(7.09, 8.10), constrained_layout=True)
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 1.02, 0.95, 0.95])
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1])
    axc = fig.add_subplot(gs[1, :])
    axd = fig.add_subplot(gs[2, 0])
    axe = fig.add_subplot(gs[2, 1])
    axf = fig.add_subplot(gs[3, :])

    neg = rec("A_LD_negative_control")
    parts = neg["value"].split()
    real_med, shuf_med = float(parts[1]), float(parts[3])
    n_real, n_shuf = [int(v) for v in neg["n"].replace("n=", "").split("/")]
    xs = np.arange(2)
    bars = [real_med, shuf_med]
    axa.bar(xs, bars, 0.5, color=[PAL["signal"], PAL["neutral"]],
            edgecolor="white", linewidth=1.0)
    for xi, v in zip(xs, bars):
        axa.text(xi, v + 0.014, f"{v:.3f}", ha="center", va="bottom",
                 fontsize=8.6)
    axa.set_xticks(xs)
    axa.set_xticklabels([f"True lead pairs\n(n = {n_real:,})",
                         f"Shuffled pairs\n(n = {n_shuf:,})"])
    axa.set_ylabel("Median lead-pair LD (r\u00b2)")
    axa.set_ylim(0, 0.82)
    axa.text(0.98, 0.97, "Shuffled pairs:\nr\u00b2 \u2265 0.5 in 0.0%",
             transform=axa.transAxes, ha="right", va="top", fontsize=8.6,
             color=PAL["ink_muted"])
    tidy(axa)
    title(axa, "LD signal is gene-local, not a pairing artefact")
    panel(axa, "a")

    keys = ["0-10000", "10000-50000", "50000-100000",
            "100000-250000", "250000-500000", "500000-1000000000"]
    dist = [r for r in aud if r["audit"] == "B_r2_distance"]
    order = {k: i for i, k in enumerate(keys)}
    dist.sort(key=lambda r: order[r["item"]])
    xd = np.arange(len(dist))
    med = [float(r["value"].split("=")[1]) for r in dist]
    axb.plot(xd, med, marker="o", ms=5.0, lw=1.7, color=PAL["ramp_dark"],
             markeredgecolor="white", markeredgewidth=1.0)
    npts = len(med)
    for i, (xi, v) in enumerate(zip(xd, med)):
        if i == npts - 1:
            axb.text(xi - 0.06, v + 0.30, f"{v:.3f}", ha="right",
                     va="bottom", fontsize=8.6)
        elif i == npts - 2:
            axb.text(xi + 0.08, v + 0.075, f"{v:.3f}", ha="left",
                     va="bottom", fontsize=8.6)
        else:
            axb.text(xi + 0.10, v + 0.055, f"{v:.3f}", ha="left",
                     va="bottom", fontsize=8.6)
    axb.set_xticks(xd)
    axb.set_xticklabels(["0\u201310", "10\u201350", "50\u2013100",
                         "100\u2013250", "250\u2013500", ">500"])
    axb.set_xlabel("Lead-pair distance (kb)")
    axb.set_ylabel("Median LD (r\u00b2)")
    axb.set_ylim(0, 1.02)
    tidy(axb)
    title(axb, "LD decays monotonically with distance")
    panel(axb, "b")

    pw = rec("D_power_balance")
    zp = pw["value"].split()
    same_z, diff_z = float(zp[1]), float(zp[3])
    d = pw["n"].replace("same_n=", "").replace("diff_n=", "")
    n_same_z, n_diff_z = [int(v) for v in d.split("/")]
    xs2 = np.arange(2)
    vals = [same_z, diff_z]
    axc.bar(xs2, vals, 0.5, color=[C_SAME, C_DIFF], edgecolor="white",
            linewidth=1.0)
    for xi, v in zip(xs2, vals):
        axc.text(xi, v + 0.14, f"{v:.2f}", ha="center", va="bottom",
                 fontsize=8.6)
    axc.set_xticks(xs2)
    axc.set_xticklabels([f"Same lead\n(n = {n_same_z:,})",
                         f"Different lead\n(n = {n_diff_z:,})"])
    axc.set_ylabel("Median |z| of lead variant")
    axc.set_ylim(0, 13.6)
    axc.text(0.5, 0.97,
             "ratio = 1.29; the same/different-lead contrast stays\n"
             "significant in all 30 layer \u00d7 decile strata (max p = 1.9e-6)",
             transform=axc.transAxes, ha="center", va="top", fontsize=8.6,
             color=PAL["ink_muted"])
    tidy(axc)
    title(axc, "Power gap persists; contrast survives stratification")
    panel(axc, "c")

    fig_supp.draw_S1(axd, axe, axf, letters=("d", "e", "f"),
                     legend_loc="inside")

    save(fig, "fig05_measurement_audit")

def fig09_disease():
    
    rows = rd(os.path.join(RES, "disease_target_ld_multi_summary.tsv"))
    allrows = [r for r in rows if r["subset"] == "all"]
    DIS = ["AF", "CKD", "RENFAIL"]
    DIS_LAB = {"AF": "Atrial fibrillation", "CKD": "Chronic kidney disease",
               "RENFAIL": "Renal failure"}
    ORGS = ["kidney", "colon", "esophagus", "atrium"]
    ORG_LAB = {"kidney": "Kidney", "colon": "Colon",
               "esophagus": "Esophagus", "atrium": "Atrium"}

    cell = {(r["disease"], r["organ"]): r for r in allrows}
    M = np.full((3, 4), np.nan)
    TXT = [["" for _ in range(4)] for _ in range(3)]
    for i, d in enumerate(DIS):
        for j, o in enumerate(ORGS):
            r = cell.get((d, o))
            adj = int(float(r["n_adjudicated"])) if r else 0
            if adj > 0:
                ntr = int(float(r["n_ld_proxy"]))
                M[i, j] = 100.0 * ntr / adj
                TXT[i][j] = f"{ntr}/{adj}\n{M[i, j]:.0f}%"
            else:
                TXT[i][j] = "\u2013"

    fig = plt.figure(figsize=(7.09, 4.15), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.9])
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[1, 0])

    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blue", ["#BFD7EE", PAL["signal"]])
    cmap.set_bad("#E6E6E6")
    axa.set_facecolor("#E6E6E6")
    im = axa.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=100,
                    aspect="auto")
    for i in range(3):
        for j in range(4):
            v = M[i, j]
            if np.isnan(v):
                col = PAL["ink_muted"]
            elif v >= 60:
                col = "white"
            else:
                col = PAL["ink"]
            axa.text(j, i, TXT[i][j], ha="center", va="center", fontsize=8.6,
                     color=col, linespacing=1.15)
    axa.set_xticks(range(4))
    axa.set_xticklabels([ORG_LAB[o] for o in ORGS])
    axa.set_yticks(range(3))
    axa.set_yticklabels([DIS_LAB[d] for d in DIS])
    axa.set_xticks(np.arange(-0.5, 4, 1), minor=True)
    axa.set_yticks(np.arange(-0.5, 3, 1), minor=True)
    axa.grid(which="minor", color="white", linewidth=1.4)
    axa.tick_params(which="minor", length=0)
    axa.tick_params(length=0)
    for s in axa.spines.values():
        s.set_visible(False)
    title(axa, "Adjudication by organ and disease")
    panel(axa, "a")

    cb = fig.colorbar(im, ax=axa, fraction=0.045, pad=0.02, aspect=13)
    cb.set_label("Transferable share of\nadjudicable entries (%)", fontsize=7.9,
                 labelpad=2)
    cb.ax.tick_params(labelsize=6.4, length=2)
    cb.outline.set_visible(False)

    org_all = {r["organ"]: r for r in allrows
               if r["disease"] == "ALL" and r["organ"] in ORGS}
    xs = np.arange(4)
    adj = [int(float(org_all[o]["n_adjudicated"])) for o in ORGS]
    nop = [int(float(org_all[o]["n_no_panel"])) for o in ORGS]
    nob = [int(float(org_all[o]["n_no_blood"])) for o in ORGS]
    axb.bar(xs, adj, 0.58, color=C_SAME, edgecolor="white", linewidth=1.0,
            label="Adjudicable")
    axb.bar(xs, nop, 0.58, bottom=adj, color=C_GRAY, edgecolor="white",
            linewidth=1.0, label="No LD panel")
    axb.bar(xs, nob, 0.58, bottom=np.array(adj) + np.array(nop),
            color=PAL["neutral"], edgecolor="white", linewidth=1.0,
            label="No blood lead")
    for xi, a, p, b_ in zip(xs, adj, nop, nob):
        tot = a + p + b_
        axb.text(xi, tot + 0.22, f"{a}/{tot}", ha="center", va="bottom",
                 fontsize=8.6)
    axb.set_xticks(xs)
    axb.set_xticklabels([ORG_LAB[o] for o in ORGS])
    axb.set_ylabel("Gene \u00d7 disease entries")
    axb.set_ylim(0, max(np.array(adj) + np.array(nop) + np.array(nob)) + 2.2)
    axb.legend(loc="upper left", handlelength=1.0, borderaxespad=0.1,
               labelspacing=0.25)
    tidy(axb)
    title(axb, "Adjudicable entries by organ")
    panel(axb, "b")

    save(fig, "fig08_disease_matrix", exclude=[cb.ax])

if __name__ == "__main__":
    fig01()
    fig02()
    fig04()
    fig05()
    fig06()
    fig07()
    fig08()
    fig09_disease()
    print("\nDone. Files in", OUT)

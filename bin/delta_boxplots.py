#!/usr/bin/env python3
"""Boxplots of per-pair deltas (value2 - value1) by comparison (not used in main.pdf).

One row per metric, one column per comparison:

* col 1 -- non-halophile vs halophile natural homologs, a single box;
* col 2 -- redesign vs non-halophile native (data/redesign_vs_nonhalo), four
  boxes: HaloMPNN, SolubleMPNN, ProteinMPNN, HyperMPNN;
* col 3 -- redesign vs halophilic native (data/redesign_vs_halo), same four.

Each panel's y-axis is centred on zero, and the y-limits are shared along every
metric row (one shared y-axis per row) so boxes are comparable across the three
comparisons.
"""
from __future__ import annotations

import csv
import os
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

import kde_metrics as km

METRICS = ["isoelectric_point", "negative_pct", "positive_pct",
           "large_hydrophobic_pct", "hydrophobicity_score"]
METRIC_LABELS = {
    "isoelectric_point": "predicted pI",
    "negative_pct": "surface negative %",
    "positive_pct": "surface positive %",
    "large_hydrophobic_pct": "surface large hydrophobic %",
    "hydrophobicity_score": "surface hydrophobicity",
}
TOOLS = ["HaloMPNN", "SolubleMPNN", "ProteinMPNN", "HyperMPNN"]
# Okabe-Ito colorblind-safe palette.
TOOL_COLORS = {"HaloMPNN": "#0072B2", "SolubleMPNN": "#E69F00",
               "ProteinMPNN": "#009E73", "HyperMPNN": "#D55E00"}
NATURAL_COLOR = "#7A7A7A"

# (column label, list of (box label, color, directory)).
COMPARISONS = [
    ("halophile\nvs non-halophile",
     [("halophile", NATURAL_COLOR, "data/paul2008_homologs_filtered")]),
    ("redesign vs\nnon-halophile native",
     [(t, TOOL_COLORS[t], f"data/redesign_vs_nonhalo/{t}") for t in TOOLS]),
    ("redesign vs\nhalophilic native",
     [(t, TOOL_COLORS[t], f"data/redesign_vs_halo/{t}") for t in TOOLS]),
]


def deltas(d: str, metric: str) -> np.ndarray:
    p = os.path.join(d, f"metric_{metric}.csv")
    if not os.path.exists(p):
        return np.array([])
    with open(p) as f:
        r = csv.reader(f); next(r)
        return np.array([float(x[3]) - float(x[2]) for x in r])


def wrap(text: str, width: int = 16) -> str:
    return "\n".join(textwrap.fill(text, width=width).split("\n"))


def main(argv=None) -> int:
    out = argv[0] if argv else "additional_figures/delta_boxplots/delta_boxplots.png"

    # Per-metric symmetric y-limit from the full delta range of every box.
    ylim = {}
    for m in METRICS:
        mx = 0.0
        for _, boxes in COMPARISONS:
            for _, _, d in boxes:
                dl = deltas(d, m)
                if dl.size:
                    mx = max(mx, float(np.max(np.abs(dl))))
        ylim[m] = mx * 1.05 or 1.0

    n_rows, n_cols = len(METRICS), len(COMPARISONS)
    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            n_rows, n_cols, squeeze=False, sharey="row",
            figsize=(3.4 * n_cols, 3.3 * n_rows), constrained_layout=True)

        for i, m in enumerate(METRICS):
            for j, (col_label, boxes) in enumerate(COMPARISONS):
                ax = axes[i][j]
                data, colors, labels = [], [], []
                for label, color, d in boxes:
                    data.append(deltas(d, m))
                    colors.append(color)
                    labels.append(label)
                positions = range(1, len(data) + 1)
                ax.axhline(0.0, color="black", linestyle="--", linewidth=1.8,
                           zorder=1.5)
                bp = ax.boxplot(
                    data, positions=list(positions), widths=0.6,
                    patch_artist=True, showfliers=True,
                    medianprops=dict(color="black", linewidth=1.4),
                    flierprops=dict(marker="o", markersize=3.5,
                                    markerfacecolor="0.3",
                                    markeredgecolor="none", alpha=0.6),
                    zorder=2)
                for patch, color in zip(bp["boxes"], colors):
                    patch.set_facecolor(color)
                    patch.set_alpha(0.65)
                    patch.set_edgecolor("0.2")

                ax.set_ylim(-ylim[m], ylim[m])
                ax.set_xlim(0.5, len(data) + 0.5)
                ax.yaxis.set_major_locator(MaxNLocator(nbins=12, symmetric=True))
                ax.tick_params(labelsize=11)
                multi = len(data) > 1     # single-box column carries no labels
                if i == 0:
                    # Comparison name plus a repeat of the box labels on top.
                    ax.set_title(col_label, fontsize=12, fontweight="bold",
                                 pad=42 if multi else 12)
                    if multi:
                        secax = ax.secondary_xaxis("top")
                        secax.set_xticks(list(positions))
                        secax.set_xticklabels(labels, rotation=45, ha="left",
                                              fontsize=10)
                        secax.tick_params(length=0)
                if j == 0:
                    ax.set_ylabel("Δ " + wrap(METRIC_LABELS[m]), fontsize=12,
                                  fontweight="bold", rotation=0,
                                  ha="right", va="center", labelpad=12)
                ax.set_xticks(list(positions))
                if i == n_rows - 1 and multi:
                    ax.set_xticklabels(labels, rotation=45, ha="right",
                                       fontsize=10)
                else:
                    ax.set_xticklabels([""] * len(data))

        fig.suptitle("Δ per pair (value2 − value1) by comparison",
                     fontsize=16, fontweight="bold")
        legend_handles = [
            Line2D([0], [0], marker="s", linestyle="none", markersize=10,
                   markerfacecolor=TOOL_COLORS[t], markeredgecolor="0.2",
                   alpha=0.65, label=t) for t in TOOLS]
        fig.legend(handles=legend_handles, loc="outside lower center",
                   ncol=4, frameon=False, fontsize=11)

        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig.savefig(out, dpi=200)
        plt.close(fig)
    print(f"# {n_rows} metrics x {n_cols} comparisons -> {out}")
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(main(sys.argv[1:]))

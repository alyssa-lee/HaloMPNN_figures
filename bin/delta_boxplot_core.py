#!/usr/bin/env python3
"""Single boxplot of the core large-hydrophobic delta (not used in main.pdf).

One axes (no grid).  Four boxes of the per-pair delta (value2 - value1) for the
redesign vs non-halophile native comparison: HaloMPNN, SolubleMPNN, ProteinMPNN,
HyperMPNN.  The natural halophile-vs-non-halophile homologs carry no core metric,
so they are omitted.  The y-axis is centred on zero.
"""
from __future__ import annotations

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

import kde_metrics as km

METRIC = "core_large_hydrophobic_pct"
METRIC_LABEL = "core large hydrophobic %"
# Drop degenerate ±100-point deltas (0%<->100% jumps) that dwarf the axis.
OUTLIER_CUTOFF = 100.0
TOOLS = ["HaloMPNN", "SolubleMPNN", "ProteinMPNN", "HyperMPNN"]
TOOL_COLORS = {"HaloMPNN": "#0072B2", "SolubleMPNN": "#E69F00",
               "ProteinMPNN": "#009E73", "HyperMPNN": "#D55E00"}
NATURAL_COLOR = "#7A7A7A"

# The five boxes per subplot: (label, color, directory).
BOXES = [("halophile vs.\nnon-halophile", NATURAL_COLOR, "data/paul2008_homologs_filtered")]
BOXES += [(t, TOOL_COLORS[t], f"data/redesign_vs_nonhalo/{t}") for t in TOOLS]



def deltas(d: str, metric: str) -> np.ndarray:
    p = os.path.join(d, f"metric_{metric}.csv")
    if not os.path.exists(p):
        return np.array([])
    with open(p) as f:
        r = csv.reader(f); next(r)
        vals = np.array([float(x[3]) - float(x[2]) for x in r])
    return vals[np.abs(vals) < OUTLIER_CUTOFF]


def main(argv=None) -> int:
    out = argv[0] if argv else "additional_figures/delta_boxplots/delta_boxplot_core.png"
    colors = [c for _, c, _ in BOXES]

    with plt.rc_context(km._kde_plot_style()):
        fig, ax = plt.subplots(figsize=(5.0, 6.8), constrained_layout=True)

        data = [deltas(d, METRIC) for _, _, d in BOXES]
        positions = range(1, len(data) + 1)
        ylim = max((float(np.max(np.abs(dl))) for dl in data if dl.size),
                   default=1.0) * 1.05

        ax.axhline(0.0, color="black", linestyle="--", linewidth=1.8,
                   zorder=1.5)
        bp = ax.boxplot(
            data, positions=list(positions), widths=0.62,
            patch_artist=True, showfliers=True,
            medianprops=dict(color="black", linewidth=1.4),
            flierprops=dict(marker="o", markersize=3.5,
                            markerfacecolor="0.3", markeredgecolor="none",
                            alpha=0.6), zorder=2)
        for patch, color in zip(bp["boxes"], colors):
            patch.set_facecolor(color); patch.set_alpha(0.65)
            patch.set_edgecolor("0.2")

        ax.set_ylim(-ylim, ylim)
        ax.set_xlim(0.5, len(data) + 0.5)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=12, symmetric=True))
        ax.set_xticks(list(positions))
        ax.set_xticklabels([lbl for lbl, _, _ in BOXES], rotation=45,
                           ha="right", fontsize=14)
        ax.tick_params(labelsize=15)
        ax.set_title("Δ " + METRIC_LABEL, fontsize=18, fontweight="bold")
        ax.set_ylabel("Δ " + METRIC_LABEL, fontsize=15)

        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig.savefig(out, dpi=200, bbox_inches="tight", pad_inches=0.2)
        plt.close(fig)
    print(f"# 1 axes x {len(BOXES)} tools -> {out}")
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(main(sys.argv[1:]))

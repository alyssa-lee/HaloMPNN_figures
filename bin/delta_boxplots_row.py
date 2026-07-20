#!/usr/bin/env python3
"""fig4 (simple): a row of per-metric delta boxplots.

One subplot per metric (a single row of 5).  Within each subplot, five boxes of
the per-pair delta (value2 - value1):

* halophile vs non-halophile natural homologs (fig2), first from the left;
* redesign vs non-halophile native (fig3/redesign_vs_nonhalo) for HaloMPNN,
  SolubleMPNN, ProteinMPNN, HyperMPNN.

The "redesign vs halophilic native" comparison is omitted.  Each subplot's
y-axis is centred on zero.
"""
from __future__ import annotations

import csv
import os
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np

import kde_metrics as km

METRICS = ["isoelectric_point", "negative_pct", "positive_pct",
           "large_hydrophobic_pct", "core_large_hydrophobic_pct"]
METRIC_LABELS = {
    "isoelectric_point": "predicted pI",
    "negative_pct": "surface negative %",
    "positive_pct": "surface positive %",
    "large_hydrophobic_pct": "surface large hydrophobic %",
    "core_large_hydrophobic_pct": "core large hydrophobic %",
}
TOOLS = ["HaloMPNN", "SolubleMPNN", "ProteinMPNN", "HyperMPNN"]
TOOL_COLORS = {"HaloMPNN": "#0072B2", "SolubleMPNN": "#E69F00",
               "ProteinMPNN": "#009E73", "HyperMPNN": "#D55E00"}
NATURAL_COLOR = "#7A7A7A"

# The five boxes per subplot: (label, color, directory).
BOXES = [("halophile vs.\nnon-halophile", NATURAL_COLOR, "fig2/data")]
BOXES += [(t, TOOL_COLORS[t], f"fig3/redesign_vs_nonhalo/{t}") for t in TOOLS]

# Drop degenerate ±100-point deltas (0%<->100% jumps) that dwarf the axis.
OUTLIER_CUTOFF = 100.0

def deltas(d: str, metric: str) -> np.ndarray:
    p = os.path.join(d, f"metric_{metric}.csv")
    if not os.path.exists(p):
        return np.array([])
    with open(p) as f:
        r = csv.reader(f); next(r)

        if metric == "core_large_hydrophobic_pct":
            vals = np.array([float(x[3]) - float(x[2]) for x in r])
            return vals[np.abs(vals) < OUTLIER_CUTOFF]

        return np.array([float(x[3]) - float(x[2]) for x in r])


def wrap(text: str, width: int = 16) -> str:
    lines = textwrap.fill(text, width=width).split("\n")
    # Never leave a trailing "%" stranded on its own line.
    merged: list[str] = []
    for ln in lines:
        if merged and ln.strip() == "%":
            merged[-1] = merged[-1] + " " + ln.strip()
        else:
            merged.append(ln)
    return "\n".join(merged)


def main(argv=None) -> int:
    out = argv[0] if argv else "fig4/delta_boxplots_row.png"
    colors = [c for _, c, _ in BOXES]

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            1, len(METRICS), squeeze=False,
            figsize=(4.4 * len(METRICS), 6.8), constrained_layout=True)

        for j, m in enumerate(METRICS):
            ax = axes[0][j]
            data = [deltas(d, m) for _, _, d in BOXES]
            positions = range(1, len(data) + 1)
            # Percentage metrics share a fixed ±36 y-axis; pI stays auto-scaled.
            if m == "isoelectric_point":
                ylim = max((float(np.max(np.abs(dl))) for dl in data if dl.size),
                           default=1.0) * 1.05
            else:
                ylim = 36.0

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
            ax.set_title("Δ " + wrap(METRIC_LABELS[m]), fontsize=18,
                         fontweight="bold")
            ax.set_ylabel("Δ " + METRIC_LABELS[m], fontsize=15)

        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig.savefig(out, dpi=200, bbox_inches="tight", pad_inches=0.2)
        plt.close(fig)
    print(f"# 1 row x {len(METRICS)} metrics -> {out}")
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(main(sys.argv[1:]))

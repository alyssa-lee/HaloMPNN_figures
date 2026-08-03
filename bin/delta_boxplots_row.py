#!/usr/bin/env python3
"""Figure 3A: a row of per-metric delta boxplots.

One subplot per metric (a single row of 5).  Within each subplot, five boxes of
the per-pair delta (value2 - value1):

* halophile vs non-halophile natural homologs, first from the left;
* redesign vs non-halophile native (data/redesign_vs_nonhalo) for HaloMPNN,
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
from matplotlib.ticker import MaxNLocator, MultipleLocator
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
TOOL_COLORS = {"HaloMPNN": "#1565C0", "SolubleMPNN": "#7B4EA3",
               "ProteinMPNN": "#8C564B", "HyperMPNN": "#C2478C"}
NATURAL_COLOR = "#7A7A7A"

# The five boxes per subplot: (label, color, directory).
BOXES = [("halophile vs.\nnon-halophile", NATURAL_COLOR, "data/paul2008_homologs_filtered")]
BOXES += [(t, TOOL_COLORS[t], f"data/redesign_vs_nonhalo/{t}") for t in TOOLS]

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


# HaloMPNN (position 2) compared against the other two MPNN variants;
# position indices refer to 1-based boxplot slots (see BOXES above).
SIG_PAIRS = [(2, 3), (2, 4), (2, 5)]


def sig_bracket(ax, x1: int, x2: int, y: float, label: str = "*") -> None:
    # x in data coordinates, y in axes-fraction coordinates (1.0 = top of
    # the plot area), so the bracket sits above the axes, clear of the data.
    trans = ax.get_xaxis_transform()
    tick = 0.012
    ax.plot([x1, x1, x2, x2], [y - tick, y, y, y - tick], color="black",
            linewidth=1.4, clip_on=False, zorder=3, transform=trans)
    ax.annotate(label, xy=((x1 + x2) / 2, y), xycoords=trans,
                xytext=(0, -10), textcoords="offset points",
                ha="center", va="bottom", fontsize=26, clip_on=False,
                zorder=3)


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
    out = argv[0] if argv else "fig3/panels/delta_boxplots_row.png"
    colors = [c for _, c, _ in BOXES]

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            1, len(METRICS), squeeze=False,
            figsize=(5.2 * len(METRICS), 9.5), constrained_layout=True)

        # Pass 1: load data and find each metric's data extent (with a
        # small margin), independent of the brackets, which now live above
        # the axes rather than in the data area.
        all_data = {}
        candidate = {}
        for m in METRICS:
            data = [deltas(d, m) for _, _, d in BOXES]
            all_data[m] = data
            top = max((float(np.max(dl)) for dl in data if dl.size), default=1.0)
            candidate[m] = top * 1.08

        # All % metrics share one symmetric y-axis, in increments of 10.
        pct_metrics = [m for m in METRICS if m != "isoelectric_point"]
        pct_limit = max(candidate[m] for m in pct_metrics)
        pct_limit = 10.0 * np.ceil(pct_limit / 10.0)
        pi_limit = float(np.ceil(candidate["isoelectric_point"]))

        for j, m in enumerate(METRICS):
            ax = axes[0][j]
            data = all_data[m]
            positions = range(1, len(data) + 1)
            ylim = pi_limit if m == "isoelectric_point" else pct_limit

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

            ax.set_xlim(0.5, len(data) + 0.5)
            ax.set_ylim(-ylim, ylim)
            if m == "isoelectric_point":
                ax.yaxis.set_major_locator(
                    MaxNLocator(nbins=12, symmetric=True, integer=True))
            else:
                ax.yaxis.set_major_locator(MultipleLocator(10))
            ax.set_xticks(list(positions))
            ax.set_xticklabels([lbl for lbl, _, _ in BOXES], rotation=45,
                               ha="right", fontsize=22)
            ax.tick_params(labelsize=22)
            ax.grid(False)
            # Extra title padding makes room for the stacked significance
            # lines, which are drawn above the axes (axes-fraction y > 1)
            # rather than in the data area.
            ax.set_title("Δ " + wrap(METRIC_LABELS[m]), fontsize=26,
                         fontweight="bold", pad=108)
            ax.set_ylabel("Δ " + METRIC_LABELS[m], fontsize=24)

            step = 0.06
            base = 1.015
            for k, (x1, x2) in enumerate(SIG_PAIRS):
                sig_bracket(ax, x1, x2, base + k * step)

        fig.suptitle(r"* p < 1$\times$10$^{-50}$", fontsize=22, y=1.04)

        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig.savefig(out, dpi=200, bbox_inches="tight", pad_inches=0.2)
        plt.close(fig)
    print(f"# 1 row x {len(METRICS)} metrics -> {out}")
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(main(sys.argv[1:]))

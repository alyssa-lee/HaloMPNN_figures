#!/usr/bin/env python3
"""Figure 4: a row of per-metric delta boxplots for the E. coli proteome.

Same layout as fig3's ``delta_boxplots_row.py``, but drawn from
data/ecoli/<Model> (``value1`` = E. coli native, ``value2`` = that model's
redesign).

One subplot per metric (a single row of 5).  Within each subplot, one box of
the per-pair delta (value2 - value1) for HaloMPNN, SolubleMPNN, ProteinMPNN
and HyperMPNN.  There is no halophile-vs-non-halophile natural comparison for
this set, so that box is dropped.  Each subplot's y-axis is centred on zero.

Brackets compare HaloMPNN against each other tool, marked with a single star
under one threshold as in fig3.  The threshold is checked against the paired
sign test in stats/sign_tests_ecoli.csv (written by
``bin/sign_test.py --ecoli``), so the caption cannot drift from the reported
statistics.
"""
from __future__ import annotations

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np

import kde_metrics as km
from delta_boxplots_row import (
    METRICS, METRIC_LABELS, TOOLS, TOOL_COLORS, deltas, sig_bracket, wrap,
)

# The four boxes per subplot: (label, color, directory).
BOXES = [(t, TOOL_COLORS[t], f"data/ecoli/{t}") for t in TOOLS]

# HaloMPNN (position 1) against each other tool; 1-based boxplot slots.
SIG_PAIRS = [(1, 2), (1, 3), (1, 4)]

SIGN_TESTS = "stats/sign_tests_ecoli.csv"
PAIRWISE = "pairwise redesign of E. coli native"

# One threshold for every bracket, as in fig3.  The weakest of the 15 HaloMPNN
# pairwise tests is p = 1.3e-10 (q = 1.4e-10), so 1e-9 is the tightest round
# threshold they all clear; check_threshold() enforces that.
SIG_EXPONENT = 9


def check_threshold() -> None:
    """Fail loudly if any bracketed test misses SIG_EXPONENT."""
    if not os.path.exists(SIGN_TESTS):
        raise SystemExit(
            f"{SIGN_TESTS} not found -- run `python3 bin/sign_test.py --ecoli`")
    with open(SIGN_TESTS) as f:
        qs = {(r["metric"], r["group"]): float(r["q_value"])
              for r in csv.DictReader(f) if r["comparison"] == PAIRWISE}
    cutoff = 10.0 ** -SIG_EXPONENT
    for m in METRICS:
        for x1, x2 in SIG_PAIRS:
            group = f"{BOXES[x1 - 1][0]} vs {BOXES[x2 - 1][0]}"
            q = qs[(m, group)]
            if not q < cutoff:
                raise SystemExit(
                    f"{group} / {m}: q = {q:.3e} does not clear the caption's "
                    f"1e-{SIG_EXPONENT} -- loosen SIG_EXPONENT")


def main(argv=None) -> int:
    out = argv[0] if argv else "fig4/panels/delta_boxplots_row_ecoli.png"
    colors = [c for _, c, _ in BOXES]
    check_threshold()

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            1, len(METRICS), squeeze=False,
            figsize=(5.2 * len(METRICS), 9.5), constrained_layout=True)

        # Pass 1: load data and find each metric's data extent, with a small
        # margin.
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

        fig.suptitle(rf"* p < 1$\times$10$^{{-{SIG_EXPONENT}}}$", fontsize=22,
                     y=1.04)

        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig.savefig(out, dpi=200, bbox_inches="tight", pad_inches=0.2)
        plt.close(fig)
    print(f"# 1 row x {len(METRICS)} metrics -> {out}")
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(main(sys.argv[1:]))

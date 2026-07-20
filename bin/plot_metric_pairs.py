#!/usr/bin/env python3
"""Plot per-protein paired-metric CSVs from ``spast_compare.py``.

Input is one or more ``metric_<key>.csv`` files: a table with the columns
``protein1, protein2, value1, value2, value2 - value1`` -- one row per ortholog
pair, ``value1`` being the metric for the first protein (group 1) and ``value2``
for the second (group 2).

Figures produced:

* ``*_pairs.png`` -- a "dumbbell" plot.  Each pair is a horizontal line from its
  group-1 value to its group-2 value; an arrowhead at the group-2 end and the
  line colour (a colorblind-friendly viridis pair) make the direction of change
  explicit (increase vs decrease).  When there are too many pairs for arrowheads
  to stay legible, the group-2 end is marked with plain dots instead.  Pairs are
  sorted by their starting (group-1) value by default, noted in the y-axis label.
  The styling thins out automatically so hundreds of lines stay legible, and the
  figure width / aspect ratio are adjustable.
* ``*_distribution.png`` -- a zero-centred box plot of the per-pair change
  ``value2 - value1``, summarising the direction and spread of the shift.
  Written only when ``--boxplot`` is given.

Requires numpy and matplotlib (as do the other plotting scripts in this repo).
"""

from __future__ import annotations

import argparse
import csv
import os

import matplotlib

matplotlib.use("Agg")  # headless: write files, never open a window
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

import mpl_font  # noqa: F401 -- registers Myriad Pro as the default font

# Enlarged default fonts for every figure this module draws.
plt.rcParams.update({
    "font.size": 13,
    "axes.titlesize": 15,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
})

# Scatter/point palette: magma (hex so np.where colour assignment works).
# Deliberately a different colormap family from the viridis histogram fills so
# the two figure types stay visually distinct.
_MAGMA = plt.get_cmap("magma")
INC_COLOR = mcolors.to_hex(_MAGMA(0.65))   # increase: value2 > value1
DEC_COLOR = mcolors.to_hex(_MAGMA(0.35))   # decrease: value2 < value1
ACCENT_COLOR = mcolors.to_hex(_MAGMA(0.50))  # box plot median/mean highlight
FLAT_COLOR = "#999999"  # no change
START_COLOR = "#cfcfcf"  # group-1 (origin) marker


def nice_ticks(lim, nbins: int = 6, integer: bool = False, steps=None) -> list:
    """"Nice" tick positions within ``lim`` (min, max).

    ``integer=True`` restricts ticks to whole numbers (e.g. pI at 4, 5, 6 ...
    rather than 4.5, 6.0 ...). ``steps`` restricts the allowed tick spacing
    (e.g. ``[1, 2, 5, 10]`` to force multiples of 10 rather than e.g. 15).
    """
    kwargs = dict(nbins=nbins, integer=integer)
    if steps is not None:
        kwargs["steps"] = steps
    ticks = MaxNLocator(**kwargs).tick_values(lim[0], lim[1])
    return [t for t in ticks if lim[0] <= t <= lim[1]]


def match_axis_ticks(ax, lim, nbins: int = 6, integer: bool = True) -> None:
    """Give a square scatter identical x and y tick locations.

    ``lim`` is the shared (min, max) applied to both axes; a single set of
    "nice" tick positions is computed once and set on x and y so the two axes
    match exactly (rather than relying on the auto-locator per axis).
    """
    ticks = nice_ticks(lim, nbins=nbins, integer=integer)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)


def category_axis_label(ax, metric: str, category: str, color: str, *,
                        axis: str, fontsize: int = 17,
                        highlight: bool = True, gap: float = 6.0) -> None:
    """Label an axis with the metric name plus a group ``category`` tag.

    The metric name is the normal axis label; the group ``category`` (e.g.
    ``halophile``) is drawn just beyond it. When ``highlight`` is set the tag
    gets a coloured background highlight matching that group's histogram fill
    (the text itself keeps the default colour); otherwise it is plain text. The
    tag is anchored to the axis label's bounding box, so it self-positions
    regardless of how many lines the metric name occupies. ``gap`` is the
    offset (in points) between the axis label and the tag; increase it (e.g.
    for large fonts) so the tag's highlight box doesn't overlap the label.
    """
    box = (dict(boxstyle="round,pad=0.25", facecolor=color, edgecolor="none",
                alpha=0.5) if highlight else None)
    if axis == "x":
        ax.set_xlabel(metric, fontsize=fontsize)
        ax.annotate(category, xy=(0.5, 0.0), xycoords=ax.xaxis.label,
                    xytext=(0, -gap), textcoords="offset points",
                    ha="center", va="top",
                    fontsize=fontsize, fontweight="bold", bbox=box,
                    annotation_clip=False)
    else:
        ax.set_ylabel(metric, fontsize=fontsize)
        ax.annotate(category, xy=(0.0, 0.5), xycoords=ax.yaxis.label,
                    xytext=(-gap, 0), textcoords="offset points",
                    rotation=90, rotation_mode="anchor",
                    ha="center", va="bottom",
                    fontsize=fontsize, fontweight="bold", bbox=box,
                    annotation_clip=False)


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------

def read_metric_csv(path: str) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    """Read protein ids and value1/value2 arrays, dropping incomplete rows.

    The difference column in the file is ignored and recomputed from
    ``value2 - value1`` so the plot is internally consistent.
    """
    p1: list[str] = []
    p2: list[str] = []
    v1: list[float] = []
    v2: list[float] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        needed = {"protein1", "protein2", "value1", "value2"}
        missing = needed - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                f"{path}: missing required column(s): {', '.join(sorted(missing))}"
            )
        for row in reader:
            try:
                a = float(row["value1"])
                b = float(row["value2"])
            except (TypeError, ValueError):
                continue  # blank/NaN value (e.g. missing pI) -> skip pair
            p1.append(row["protein1"])
            p2.append(row["protein2"])
            v1.append(a)
            v2.append(b)
    if not v1:
        raise SystemExit(f"{path}: no rows with numeric value1 and value2")
    return p1, p2, np.asarray(v1), np.asarray(v2)


# --------------------------------------------------------------------------
# Distribution plot
# --------------------------------------------------------------------------

def plot_distribution(
    diff: np.ndarray,
    path: str,
    metric_label: str,
    name1: str,
    name2: str,
) -> None:
    fig, ax = plt.subplots(figsize=(5.5, 6))

    ax.boxplot(
        diff, widths=0.4, showfliers=True,
        medianprops=dict(color=ACCENT_COLOR, linewidth=2),
        boxprops=dict(color="#3a3a3a"),
        whiskerprops=dict(color="#3a3a3a"),
        capprops=dict(color="#3a3a3a"),
        flierprops=dict(marker="o", markersize=3, markerfacecolor="none",
                        markeredgecolor="#3a3a3a", alpha=0.5),
    )

    # Light jitter strip so individual pairs are visible when not too many.
    if len(diff) <= 400:
        x = np.random.default_rng(0).normal(1.0, 0.035, size=len(diff))
        ax.scatter(x, diff, s=8, color="#3a3a3a", alpha=0.25, zorder=3)

    ax.axhline(0, color="0.4", linewidth=1, linestyle="--", zorder=1)
    mean_d = float(np.mean(diff))
    ax.axhline(mean_d, color=ACCENT_COLOR, linewidth=1.2, zorder=1)

    # Centre the y-axis on zero so the direction of change is read symmetrically.
    span = float(np.max(np.abs(diff))) or 1.0
    ax.set_ylim(-span * 1.08, span * 1.08)

    ax.set_xticks([1])
    ax.set_xticklabels([f"{name2} − {name1}\n(n={len(diff)})"], fontsize=13)
    ax.set_ylabel(f"Change in {metric_label}  ({name2} − {name1})",
                  fontsize=14, fontweight="bold")
    ax.set_title(f"Distribution of change in {metric_label}",
                 fontsize=15, fontweight="bold")
    ax.annotate(f"mean = {mean_d:+.3g}\nmedian = {np.median(diff):+.3g}",
                xy=(0.98, 0.98), xycoords="axes fraction",
                ha="right", va="top", fontsize=12,
                bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------
# Dumbbell (paired) plot
# --------------------------------------------------------------------------

def plot_pairs(
    p1: list[str],
    p2: list[str],
    v1: np.ndarray,
    v2: np.ndarray,
    path: str,
    metric_label: str,
    name1: str,
    name2: str,
    sort_by: str,
    max_labels: int,
    width: float = 9.0,
    aspect: float = 1.5,
) -> None:
    # Sort by the primary key, breaking ties by the per-pair difference so that
    # pairs starting at the same value are ordered by how much they change.
    diff = v2 - v1
    primary = {"value1": v1, "value2": v2, "difference": diff}[sort_by]
    secondary = v1 if sort_by == "difference" else diff
    # np.lexsort treats its last key as primary.
    order = np.lexsort((secondary, primary))
    v1, v2, diff = v1[order], v2[order], diff[order]
    labels = [f"{p1[i]} → {p2[i]}" for i in order]
    n = len(v1)
    y = np.arange(n)

    inc = v2 > v1
    dec = v2 < v1
    colors = np.where(inc, INC_COLOR, np.where(dec, DEC_COLOR, FLAT_COLOR))

    # Cap the figure height at ``aspect`` x width even for thousands of pairs:
    # beyond a few hundred pairs the rows are then sub-line spaced, and the thin,
    # semi-transparent lines read as a density band whose shape (sorted start
    # "spine" + coloured spread) shows what's going on.  ``aspect`` is the
    # maximum height:width ratio (default 1.5).
    height = float(np.clip(0.18 * n, 4.0, aspect * width))
    if n <= 40:
        lw, alpha, msize = 1.6, 0.9, 26
    elif n <= 150:
        lw, alpha, msize = 0.9, 0.7, 12
    elif n <= 600:
        lw, alpha, msize = 0.6, 0.55, 5
    else:
        lw, alpha, msize = 0.5, 0.40, 3
    draw_arrows = n <= 400  # arrowheads merge into noise past a few hundred

    fig, ax = plt.subplots(figsize=(width, height))

    segments = np.stack(
        [np.column_stack([v1, y]), np.column_stack([v2, y])], axis=1
    )
    ax.add_collection(
        LineCollection(segments, colors=colors, linewidths=lw, alpha=alpha, zorder=2)
    )

    # The group-1 origin dots always form a clean sorted "spine".  At the
    # group-2 end, arrowheads show direction when sparse enough to stay legible;
    # once too cramped for arrowheads they collapse into plain dots instead
    # (still colour-coded by direction).
    ax.scatter(v1, y, s=msize, color=START_COLOR, edgecolors="none", zorder=3)
    flat = ~inc & ~dec
    if draw_arrows:
        ax.scatter(v2[inc], y[inc], s=msize, marker=">", color=INC_COLOR,
                   edgecolors="none", zorder=4)
        ax.scatter(v2[dec], y[dec], s=msize, marker="<", color=DEC_COLOR,
                   edgecolors="none", zorder=4)
        ax.scatter(v2[flat], y[flat], s=msize, marker="o",
                   color=FLAT_COLOR, edgecolors="none", zorder=4)
    else:
        ax.scatter(v2[inc], y[inc], s=msize, marker="o", color=INC_COLOR,
                   edgecolors="none", zorder=4)
        ax.scatter(v2[dec], y[dec], s=msize, marker="o", color=DEC_COLOR,
                   edgecolors="none", zorder=4)
        ax.scatter(v2[flat], y[flat], s=msize, marker="o",
                   color=FLAT_COLOR, edgecolors="none", zorder=4)

    pad = 0.02 * (max(v2.max(), v1.max()) - min(v1.min(), v2.min()) or 1.0)
    ax.set_xlim(min(v1.min(), v2.min()) - pad, max(v1.max(), v2.max()) + pad)
    ax.set_ylim(-1, n)

    if n <= max_labels:
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=max(7, min(12, 800 // max(n, 1))))
    else:
        ax.set_yticks([])

    sort_desc = {
        "value1": f"{name1} value",
        "value2": f"{name2} value",
        "difference": f"change ({name2} − {name1})",
    }[sort_by]
    ax.set_xlabel(metric_label, fontsize=14, fontweight="bold")
    ax.set_ylabel(f"Protein pair (ranked by {sort_desc})",
                  fontsize=14, fontweight="bold")
    ax.set_title(f"{metric_label}: {name1} → {name2} per protein pair",
                 fontsize=15, fontweight="bold")

    n_inc, n_dec = int(inc.sum()), int(dec.sum())
    # Legend markers match the plot: arrowheads when drawn, dots when cramped.
    inc_marker = ">" if draw_arrows else "o"
    dec_marker = "<" if draw_arrows else "o"
    legend_handles = [
        Line2D([0], [0], color=START_COLOR, marker="o", linestyle="none",
               markersize=7, label=f"{name1} (start)"),
        Line2D([0], [0], color=INC_COLOR, marker=inc_marker, linestyle="-",
               markersize=7, label=f"increase → {name2}  (n={n_inc})"),
        Line2D([0], [0], color=DEC_COLOR, marker=dec_marker,
               linestyle="-", markersize=7, label=f"decrease → {name2}  (n={n_dec})"),
    ]
    ax.legend(handles=legend_handles, loc="lower right", frameon=True,
              fontsize=12, framealpha=0.9)
    ax.grid(axis="x", color="0.9", linewidth=0.6)
    ax.set_axisbelow(True)

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="plot_metric_pairs",
        description="Plot a per-protein paired-metric CSV from spast_compare.py.",
    )
    p.add_argument("csvs", nargs="+",
                   help="one or more metric_<key>.csv files "
                        "(protein1,protein2,value1,value2,...)")
    p.add_argument("--outdir", default=None,
                   help="output directory; files are named by the CSV stem "
                        "(default: alongside each input CSV)")
    p.add_argument("--out-prefix", default=None,
                   help="output path prefix (overrides --outdir); with multiple "
                        "CSVs the file stem is appended")
    p.add_argument("--metric-label", default=None,
                   help="axis label for the metric; only honoured with a single "
                        "CSV (default: derived from filename)")
    p.add_argument("--name1", default="value1",
                   help="display name for group 1 / value1 (default: value1)")
    p.add_argument("--name2", default="value2",
                   help="display name for group 2 / value2 (default: value2)")
    p.add_argument("--sort-by", choices=("value1", "value2", "difference"),
                   default="value1",
                   help="order pairs in the dumbbell plot (default: value1 / start)")
    p.add_argument("--max-labels", type=int, default=60,
                   help="hide per-pair y labels above this many pairs (default: 60)")
    p.add_argument("--width", type=float, default=9.0,
                   help="dumbbell figure width in inches (default: 9.0)")
    p.add_argument("--aspect", type=float, default=1.5,
                   help="maximum dumbbell height:width ratio; raise for taller "
                        "figures, lower for wider ones (default: 1.5)")
    p.add_argument("--boxplot", action="store_true",
                   help="also write the zero-centred box plot of the per-pair "
                        "change (*_distribution.png); off by default")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    single = len(args.csvs) == 1

    for path in args.csvs:
        p1, p2, v1, v2 = read_metric_csv(path)

        stem = os.path.splitext(os.path.basename(path))[0]
        metric_label = (args.metric_label if (args.metric_label and single)
                        else stem.replace("metric_", "").replace("_", " "))
        if args.out_prefix:
            prefix = args.out_prefix if single else f"{args.out_prefix}_{stem}"
        elif args.outdir:
            prefix = os.path.join(args.outdir, stem)
        else:
            prefix = os.path.join(os.path.dirname(path) or ".", stem)

        out_dir = os.path.dirname(prefix)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        pairs_path = f"{prefix}_pairs.png"

        plot_pairs(p1, p2, v1, v2, pairs_path, metric_label, args.name1, args.name2,
                   args.sort_by, args.max_labels, width=args.width, aspect=args.aspect)

        print(f"# {len(v1)} pairs plotted ({metric_label})")
        print(f"# pairs        -> {pairs_path}")
        if args.boxplot:
            dist_path = f"{prefix}_distribution.png"
            plot_distribution(v2 - v1, dist_path, metric_label, args.name1, args.name2)
            print(f"# distribution -> {dist_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

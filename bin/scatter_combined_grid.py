#!/usr/bin/env python3
"""Poster figure: natural-homolog scatters (top row) over redesign scatters (bottom row).

Top row -- non-halophile native (x) vs. halophile native (y), from
``--native-halo-dir`` (data/paul2008_homologs_filtered).
Bottom row -- non-halophile native (x) vs. HaloMPNN redesign (y), from
``--redesign-dir`` (data/redesign_vs_nonhalo/HaloMPNN).

One column per metric, y = x diagonal, points coloured by direction of
change. Axis category tags reuse the same colors as the combined histogram
row (hist_combined_row.py). Fonts are scaled up for poster legibility.
"""

from __future__ import annotations

import argparse
import csv
import os

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import kde_metrics as km
from hist_joint_grid import METRIC_LABELS, wrap, discover_metrics, _padded_lim
from hist_combined_row import NONHALO_COLOR, HALO_COLOR, REDESIGN_COLOR, tick_nbins, tick_steps
from plot_metric_pairs import (
    INC_COLOR, DEC_COLOR, FLAT_COLOR, nice_ticks, category_axis_label,
)

FONTSIZE = 48
TITLE_SIZE = 50
TICK_SIZE = 36
LEGEND_SIZE = 48


def poster_style() -> dict:
    style = km._kde_plot_style()
    style.update({
        "font.size": FONTSIZE,
        "axes.titlesize": TITLE_SIZE,
        "axes.labelsize": FONTSIZE,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "legend.fontsize": LEGEND_SIZE,
        "axes.grid": False,
        "axes.linewidth": 2.4,
        "xtick.major.width": 2.4,
        "ytick.major.width": 2.4,
    })
    return style


def read_metric_values_with_ids(path: str):
    """Like ``km.read_metric_values`` but also returns the protein1/protein2
    ids (same row filtering: only rows with numeric value1 and value2)."""
    p1: list[str] = []
    p2: list[str] = []
    v1: list[float] = []
    v2: list[float] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            try:
                a = float(row["value1"])
                b = float(row["value2"])
            except (TypeError, ValueError, KeyError):
                continue
            p1.append(row.get("protein1", ""))
            p2.append(row.get("protein2", ""))
            v1.append(a)
            v2.append(b)
    return p1, p2, np.asarray(v1), np.asarray(v2)


def _point_style(n: int) -> tuple[float, float]:
    if n <= 60:
        return 140.0, 0.9
    if n <= 300:
        return 80.0, 0.75
    if n <= 1000:
        return 40.0, 0.55
    return 22.0, 0.40


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Two-row poster figure: natural-homolog scatters (non-halophile vs. "
                    "halophile native) over redesign scatters (non-halophile "
                    "native vs. redesign)."
    )
    parser.add_argument("native_halo_dir",
                        help="set dir with metric_<key>.csv holding "
                             "value1=non-halophile native, value2=halophile "
                             "native (e.g. data/paul2008_homologs_filtered)")
    parser.add_argument("redesign_dir",
                        help="set dir with metric_<key>.csv whose value2 is "
                             "the redesign values (e.g. "
                             "data/redesign_vs_nonhalo/HaloMPNN)")
    parser.add_argument("--metrics", nargs="+", default=[
        "isoelectric_point", "negative_pct", "positive_pct",
        "large_hydrophobic_pct", "core_large_hydrophobic_pct",
    ], help="explicit metric-key column order")
    parser.add_argument("--nonhalo-name", default="non-halophile native")
    parser.add_argument("--halo-name", default="halophile native")
    parser.add_argument("--redesign-name",
                        default="HaloMPNN redesign of non-halophile native",
                        help="full name, used for the row header")
    parser.add_argument("--nonhalo-tag", default="non-halophile",
                        help="short tag used for the scatter x-axis category label")
    parser.add_argument("--halo-tag", default="halophile",
                        help="short tag used for the scatter y-axis category label")
    parser.add_argument("--redesign-tag", default="redesign",
                        help="short tag used for the scatter y-axis category label")
    parser.add_argument("-o", "--out", default="scatter_combined_grid.png")
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--highlight-groups", action="store_true", default=True)
    parser.add_argument("--star-protein1", default="Q88EH6",
                        help="protein1 id to mark with a black star in every panel")
    parser.add_argument("--star-protein2", default="Q5UXS3",
                        help="protein2 id (top row only) to mark with a black star")
    args = parser.parse_args(argv)

    metrics = discover_metrics(args.native_halo_dir, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found")
    n_cols = len(metrics)

    row_dirs = [args.native_halo_dir, args.redesign_dir]
    row_colors = [(NONHALO_COLOR, HALO_COLOR), (NONHALO_COLOR, REDESIGN_COLOR)]
    row_names = [(args.nonhalo_tag, args.halo_tag),
                 (args.nonhalo_tag, args.redesign_tag)]

    with plt.rc_context(poster_style()):
        fig, axes = plt.subplots(
            2, n_cols, squeeze=False,
            figsize=(max(9.6 * n_cols, 9.8), 25.5),
            constrained_layout=False,
        )
        fig.subplots_adjust(left=0.08, right=0.98, top=0.81, bottom=0.23,
                            wspace=0.85, hspace=1.5)

        for j, key in enumerate(metrics):
            wrapped = wrap(METRIC_LABELS.get(key, key.replace("_", " ")))

            # Shared x/y range down the column across both rows, computed the
            # same way as the poster histogram's shared x-range (pooled over
            # non-halophile native, halophile native, and redesign, then
            # nice_ticks(nbins=8)), so the scatter axes line up with it.
            pooled = []
            per_row = []
            for d in row_dirs:
                path = os.path.join(d, f"metric_{key}.csv")
                if os.path.exists(path):
                    p1, p2, v1, v2 = read_metric_values_with_ids(path)
                    per_row.append((p1, p2, v1, v2))
                    pooled.extend((v1, v2))
                else:
                    per_row.append(None)
            all_vals = np.concatenate(pooled) if pooled else None
            lim = _padded_lim(all_vals) if all_vals is not None else (0.0, 1.0)
            ticks = nice_ticks(lim, nbins=tick_nbins(key), integer=True, steps=tick_steps(key))

            for i, vals in enumerate(per_row):
                ax = axes[i][j]
                ax.tick_params(labelsize=TICK_SIZE)
                name1, name2 = row_names[i]
                color1, color2 = row_colors[i]
                if vals is not None and len(vals[3]):
                    p1, p2, v1, v2 = vals
                    inc = v2 > v1
                    dec = v2 < v1
                    colors = np.where(inc, INC_COLOR,
                                      np.where(dec, DEC_COLOR, FLAT_COLOR))
                    size, alpha = _point_style(len(v1))
                    ax.plot(lim, lim, linestyle="--", color="0.4",
                            linewidth=1.6, zorder=1)
                    ax.scatter(v1, v2, s=size, c=colors, alpha=alpha,
                               edgecolors="none", zorder=3)
                    # Mark the highlighted protein pair with a black star in
                    # every panel. Top row matches on both protein1 and
                    # protein2; the bottom (redesign) row matches on
                    # protein1 only, since protein2 there is the redesign of
                    # the same protein.
                    star_idx = [
                        k for k in range(len(v1))
                        if p1[k] == args.star_protein1
                        and (i == 1 or p2[k] == args.star_protein2)
                    ]
                    if star_idx:
                        ax.scatter(np.asarray(v1)[star_idx], np.asarray(v2)[star_idx],
                                   marker="*", s=1400, color="black",
                                   edgecolors="none", zorder=4)
                    ax.set_xlim(lim)
                    ax.set_ylim(lim)
                    ax.set_xticks(ticks)
                    ax.set_yticks(ticks)
                    ax.set_box_aspect(1)
                else:
                    ax.text(0.5, 0.5, "no data", ha="center", va="center",
                            transform=ax.transAxes, fontsize=FONTSIZE, color="0.6")
                    ax.set_xticks([])
                    ax.set_yticks([])

                if i == 0:
                    ax.set_title(wrapped, fontsize=TITLE_SIZE, fontweight="bold", pad=14)
                category_axis_label(ax, wrapped, name1, color1, axis="x",
                                    fontsize=FONTSIZE, highlight=args.highlight_groups)
                category_axis_label(ax, wrapped, name2, color2, axis="y",
                                    fontsize=FONTSIZE, highlight=args.highlight_groups,
                                    gap=18.0)

        handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=32, label="increase"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=32, label="decrease"),
            Line2D([0], [0], marker="*", linestyle="none", color="black",
                   markersize=48, label="Acetyl-CoA synthetase"),
        ]
        fig.legend(handles=handles, loc="lower center",
                   bbox_to_anchor=(0.5, 0.02), ncol=3, frameon=False,
                   fontsize=LEGEND_SIZE)

        row_titles = ["halophile native vs. non-halophile native",
                      "HaloMPNN redesign vs. non-halophile native"]
        ROW_TITLE_SIZE = TITLE_SIZE + 16
        for i, title in enumerate(row_titles):
            pos = axes[i][0].get_position()
            fig.text(0.08, pos.y1 + 0.07, title, ha="left", va="bottom",
                      fontsize=ROW_TITLE_SIZE, fontweight="bold")

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# 2 rows x {n_cols} metrics -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

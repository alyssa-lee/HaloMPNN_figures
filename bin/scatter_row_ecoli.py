#!/usr/bin/env python3
"""Poster figure: one row of native-vs-redesign scatters, one column per metric.

Same format as the two-row ``scatter_combined_grid.py``, minus the
halophile-native row: for sets that have no halophile-native counterpart
(e.g. data/ecoli/<Model>, where ``value1`` is the E. coli native and
``value2`` the HaloMPNN redesign) there is only the redesign row.

x = native (``value1``), y = redesign (``value2``), y = x diagonal, points
coloured by direction of change. The axis category tags reuse the colors of
the matching combined histogram row (hist_combined_row_ecoli.png). Fonts are
scaled up for poster legibility.
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from hist_joint_grid import METRIC_LABELS, wrap, discover_metrics, _padded_lim
from hist_combined_row import REDESIGN_COLOR, tick_nbins, tick_steps
from plot_metric_pairs import INC_COLOR, DEC_COLOR, FLAT_COLOR, nice_ticks, category_axis_label
from scatter_combined_grid import (
    FONTSIZE, TITLE_SIZE, TICK_SIZE, LEGEND_SIZE,
    poster_style, read_metric_values_with_ids, _point_style,
)

# Grey native / green redesign, matching hist_combined_row_ecoli.png.
NATIVE_COLOR = "#999999"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="One-row poster figure: native (x) vs. redesign (y) "
                    "scatters, one column per metric."
    )
    parser.add_argument("redesign_dir",
                        help="set dir with metric_<key>.csv holding "
                             "value1=native, value2=redesign (e.g. "
                             "data/ecoli/HaloMPNN)")
    parser.add_argument("--metrics", nargs="+", default=[
        "isoelectric_point", "negative_pct", "positive_pct",
        "large_hydrophobic_pct", "core_large_hydrophobic_pct",
    ], help="explicit metric-key column order")
    parser.add_argument("--native-name", default="E. coli native",
                        help="full native name, used for the row header")
    parser.add_argument("--redesign-name", default="HaloMPNN redesign",
                        help="full redesign name, used for the row header")
    parser.add_argument("--native-tag", default="native",
                        help="short tag used for the scatter x-axis category label")
    parser.add_argument("--redesign-tag", default="redesign",
                        help="short tag used for the scatter y-axis category label")
    parser.add_argument("--native-color", default=NATIVE_COLOR)
    parser.add_argument("--redesign-color", default=REDESIGN_COLOR)
    parser.add_argument("-o", "--out", default="scatter_row.png")
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--highlight-groups", action="store_true", default=True)
    args = parser.parse_args(argv)

    metrics = discover_metrics(args.redesign_dir, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found")
    n_cols = len(metrics)

    with plt.rc_context(poster_style()):
        fig, axes = plt.subplots(
            1, n_cols, squeeze=False,
            figsize=(max(9.6 * n_cols, 9.8), 13.6),
            constrained_layout=False,
        )
        axes = axes[0]
        # Extra head- and footroom so the row header clears the per-panel
        # titles and the legend clears the two-line x labels + native tags.
        fig.subplots_adjust(left=0.08, right=0.98, top=0.71, bottom=0.365,
                            wspace=0.85)

        for j, key in enumerate(metrics):
            ax = axes[j]
            ax.tick_params(labelsize=TICK_SIZE)
            wrapped = wrap(METRIC_LABELS.get(key, key.replace("_", " ")))
            path = os.path.join(args.redesign_dir, f"metric_{key}.csv")

            if os.path.exists(path):
                _, _, v1, v2 = read_metric_values_with_ids(path)
            else:
                v1 = v2 = np.asarray([])

            if len(v2):
                # Shared x/y range, computed the same way as the poster
                # histogram's x-range (pooled over native and redesign, then
                # nice_ticks), so the scatter axes line up with it.
                pooled = np.concatenate([v1, v2])
                lim = _padded_lim(pooled)
                ticks = nice_ticks(lim, nbins=tick_nbins(key), integer=True,
                                   steps=tick_steps(key))
                colors = np.where(v2 > v1, INC_COLOR,
                                  np.where(v2 < v1, DEC_COLOR, FLAT_COLOR))
                size, alpha = _point_style(len(v1))
                ax.plot(lim, lim, linestyle="--", color="0.4",
                        linewidth=1.6, zorder=1)
                ax.scatter(v1, v2, s=size, c=colors, alpha=alpha,
                           edgecolors="none", zorder=3)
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

            ax.set_title(wrapped, fontsize=TITLE_SIZE, fontweight="bold", pad=14)
            category_axis_label(ax, wrapped, args.native_tag, args.native_color,
                                axis="x", fontsize=FONTSIZE,
                                highlight=args.highlight_groups)
            category_axis_label(ax, wrapped, args.redesign_tag, args.redesign_color,
                                axis="y", fontsize=FONTSIZE,
                                highlight=args.highlight_groups, gap=18.0)

        handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=32, label="increase"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=32, label="decrease"),
        ]
        fig.legend(handles=handles, loc="lower center",
                   bbox_to_anchor=(0.5, 0.02), ncol=len(handles), frameon=False,
                   fontsize=LEGEND_SIZE)

        pos = axes[0].get_position()
        fig.text(0.08, pos.y1 + 0.10,
                 f"{args.redesign_name} vs. {args.native_name}",
                 ha="left", va="bottom", fontsize=TITLE_SIZE + 16,
                 fontweight="bold")

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# 1 row x {n_cols} metrics -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

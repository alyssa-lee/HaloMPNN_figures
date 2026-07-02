#!/usr/bin/env python3
"""Plot a single histogram of predicted pI values.

Takes a CSV with the header ``Entry,pred_pI`` (one row per protein) and draws a
single histogram of the ``pred_pI`` column (raw counts by default, or a density
with ``--density``), styled like the other
plotting scripts (``mod_ipc_kdep`` look via ``kde_metrics._kde_plot_style``,
colorblind-friendly viridis fill).
"""

from __future__ import annotations

import argparse
import csv

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
import numpy as np

import kde_metrics as km  # reuse style helpers / palette


def read_values(path: str, column: str) -> np.ndarray:
    """Read the numeric ``column`` from a CSV, skipping blank/non-numeric rows."""
    vals: list[float] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if column not in (reader.fieldnames or []):
            raise SystemExit(f"{path}: missing required column: {column}")
        for row in reader:
            try:
                vals.append(float(row[column]))
            except (TypeError, ValueError):
                continue
    if not vals:
        raise SystemExit(f"{path}: no numeric values in column {column}")
    return np.asarray(vals)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Single histogram of a CSV column (default: pred_pI); raw "
                    "counts by default, or a density with --density."
    )
    parser.add_argument("csv", help="input CSV with headers Entry,pred_pI")
    parser.add_argument("--column", default="pred_pI",
                        help="column to histogram (default: pred_pI)")
    parser.add_argument("--xlabel", default="predicted pI",
                        help="x-axis label (default: predicted pI)")
    parser.add_argument("--title", default=None,
                        help="plot title (default: '<xlabel> distribution')")
    parser.add_argument("--bins", type=int, default=30,
                        help="number of histogram bins (default: 30)")
    parser.add_argument("--density", action="store_true",
                        help="normalise to a density (default: raw counts)")
    parser.add_argument("-o", "--out", default="hist_single.png",
                        help="output image path (default: hist_single.png)")
    parser.add_argument("--dpi", type=int, default=150, help="output DPI (default: 150)")
    args = parser.parse_args(argv)

    vals = read_values(args.csv, args.column)
    edges = km.hist_edges(vals, args.bins)
    title = args.title or f"{args.xlabel} distribution"

    with plt.rc_context(km._kde_plot_style()):
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.hist(vals, bins=edges, density=args.density, alpha=0.6,
                color=km.DIFF_COLOR, edgecolor="white", linewidth=0.5)
        ax.set_xlabel(args.xlabel, fontsize=16)
        ax.set_ylabel("Density" if args.density else "Count", fontsize=16)
        ax.set_title(title, fontsize=17, fontweight="bold")
        fig.tight_layout()
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# {vals.size} values -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

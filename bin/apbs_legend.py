#!/usr/bin/env python3
"""Standalone colorbar legend for APBS electrostatic surface potential
figures (e.g. pdb/acetyl_coA_synthetase/images/Q5UXS3_front.png):
red = negative, white = neutral, blue = positive.
"""

from __future__ import annotations

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

FONTSIZE = 20

# Same red-white-blue convention as the APBS surface renders.
APBS_CMAP = LinearSegmentedColormap.from_list(
    "apbs_rwb", ["#ff0000", "#ffffff", "#0000ff"]
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--out", default="apbs_legend.png")
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--neg-label", default="negative")
    parser.add_argument("--pos-label", default="positive")
    args = parser.parse_args(argv)

    fig, ax = plt.subplots(figsize=(6.0, 1.6))
    fig.subplots_adjust(left=0.05, right=0.95, top=0.85, bottom=0.45)

    gradient = [[i / 255 for i in range(256)]]
    ax.imshow(gradient, cmap=APBS_CMAP, aspect="auto",
              extent=(0, 1, 0, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(1.5)
        spine.set_color("black")

    ax.text(0.0, -0.35, args.neg_label, transform=ax.transAxes,
            ha="left", va="top", fontsize=FONTSIZE, color="#cc0000",
            fontweight="bold")
    ax.text(1.0, -0.35, args.pos_label, transform=ax.transAxes,
            ha="right", va="top", fontsize=FONTSIZE, color="#0000cc",
            fontweight="bold")

    fig.savefig(args.out, dpi=args.dpi)
    plt.close(fig)
    print(f"# wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

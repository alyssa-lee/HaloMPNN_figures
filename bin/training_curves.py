#!/usr/bin/env python3
"""Figure S3: HaloMPNN training curves from the training log.

Reads the per-epoch lines of ``HaloMPNN_trained_model/log.txt``::

    epoch: 1, step: 59, time: 12.4, train: 22.255, valid: 16.707, train_acc: 0.080, valid_acc: 0.120

where ``train``/``valid`` are perplexity and ``train_acc``/``valid_acc`` are
sequence recovery accuracy, and writes one PNG per quantity.  Styled to match
the other figures (Myriad Pro, viridis pair, despined axes) with the axis
labels and legend carrying the whole figure -- the panel titles and
hyperparameter dumps written by the training script are dropped, since the
hyperparameters are given in Table S3 and the caption names the panels.
"""

from __future__ import annotations

import argparse
import os
import re

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
import numpy as np

import mpl_font  # noqa: F401  -- registers Myriad Pro as the default family
import kde_metrics as km  # reuse style helpers / palette

LOG = "HaloMPNN_trained_model/log.txt"

# Same two-colour pair the native/redesign panels use, so the supplement reads
# as part of the same set.
TRAIN_COLOR, VALID_COLOR = km.group_colors(2)

_EPOCH_RE = re.compile(
    r"epoch:\s*(\d+),\s*step:\s*(\d+),.*?"
    r"train:\s*([-\d.]+),\s*valid:\s*([-\d.]+),\s*"
    r"train_acc:\s*([-\d.]+),\s*valid_acc:\s*([-\d.]+)"
)


def read_log(path: str) -> dict[str, np.ndarray]:
    """Parse the per-epoch rows of a ProteinMPNN-style training log."""
    rows: list[tuple[float, ...]] = []
    with open(path) as fh:
        for line in fh:
            m = _EPOCH_RE.search(line)
            if m:
                rows.append(tuple(float(g) for g in m.groups()))
    if not rows:
        raise SystemExit(f"{path}: no 'epoch: ...' rows found")
    a = np.asarray(rows)
    return {"epoch": a[:, 0], "step": a[:, 1], "train_ppl": a[:, 2],
            "valid_ppl": a[:, 3], "train_acc": a[:, 4], "valid_acc": a[:, 5]}


def plot_curve(x, train, valid, ylabel: str, out: str, dpi: int,
               legend_loc: str) -> None:
    with plt.rc_context(km._kde_plot_style()):
        fig, ax = plt.subplots(figsize=(9, 4.2))
        ax.plot(x, train, color=TRAIN_COLOR, linewidth=1.0, alpha=0.85,
                label="training")
        ax.plot(x, valid, color=VALID_COLOR, linewidth=1.8, label="validation")
        ax.set_xlabel("Training epoch")
        ax.set_ylabel(ylabel)
        ax.set_xlim(0, x.max())
        ax.legend(loc=legend_loc, frameon=False)
        fig.tight_layout()
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig.savefig(out, dpi=dpi)
        plt.close(fig)
    print(f"# {ylabel.lower()} -> {out}")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--log", default=LOG, help=f"training log (default: {LOG})")
    p.add_argument("--accuracy-out", default="figS3/training_accuracy.png")
    p.add_argument("--perplexity-out", default="figS3/training_perplexity.png")
    p.add_argument("--dpi", type=int, default=200, help="output DPI (default: 200)")
    args = p.parse_args(argv)

    d = read_log(args.log)
    plot_curve(d["epoch"], d["train_acc"], d["valid_acc"],
               "Sequence recovery accuracy", args.accuracy_out, args.dpi,
               legend_loc="lower right")
    plot_curve(d["epoch"], d["train_ppl"], d["valid_ppl"],
               "Perplexity", args.perplexity_out, args.dpi,
               legend_loc="upper right")

    print(f"# {int(d['epoch'][-1])} epochs, {int(d['step'][-1])} optimizer steps; "
          f"final accuracy train={d['train_acc'][-1]:.3f} valid={d['valid_acc'][-1]:.3f}, "
          f"final perplexity train={d['train_ppl'][-1]:.3f} valid={d['valid_ppl'][-1]:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

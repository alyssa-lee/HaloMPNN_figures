#!/usr/bin/env bash
# Not in main.pdf.  Full grid of per-pair delta boxplots (value2 - value1):
# one row per comparison (non-halophile vs. halophile; redesign vs.
# non-halophile native; redesign vs. halophilic native) and one column per
# metric, y-axis centred on zero with limits shared down each metric column.
# Figure 3A uses the single-row version (fig3/make_fig3.sh) instead.
#
# Run ../../data/prepare_data.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/delta_boxplots.py additional_figures/delta_boxplots/delta_boxplots.png

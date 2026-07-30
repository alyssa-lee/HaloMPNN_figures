#!/usr/bin/env bash
# Not in main.pdf.  A single standalone boxplot (no grid) of the core
# large-hydrophobic delta for the four redesign-vs-non-halophile-native tools.
#
# Run ../../data/prepare_data.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/delta_boxplot_core.py additional_figures/delta_boxplots/delta_boxplot_core.png

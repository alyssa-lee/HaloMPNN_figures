#!/usr/bin/env bash
# Figure 3 -- "HaloMPNN designs proteins towards halophilic properties more
# effectively than SolubleMPNN, ProteinMPNN, or HyperMPNN."
#
# Builds the plot panel that is assembled in fig3.ai:
#   panels/delta_boxplots_row.png  (A) one row of per-metric delta boxplots;
#       each subplot holds five boxes -- halophile vs. non-halophile first,
#       then the four redesign-vs-non-halophile-native tools.
# Panels B, C and D are the top-substitution tables built by
#   python3 bin/spast_figures.py
# from the alignments in ../redesign/ (see ../redesign/spast_matrices).
#
# Run ../data/prepare_data.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/delta_boxplots_row.py fig3/panels/delta_boxplots_row.png

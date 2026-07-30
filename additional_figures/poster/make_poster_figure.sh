#!/usr/bin/env bash
# Not in main.pdf.  Poster figure: combines the natural halophile/non-halophile
# comparison and the HaloMPNN redesign into a single row of histograms, with
# the two natives as outlines and the redesign filled.
#
# Run ../../data/prepare_data.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/hist_combined_row.py \
  data/paul2008_homologs_filtered data/redesign_vs_nonhalo/HaloMPNN \
  -o "additional_figures/poster/hist_combined_row_HaloMPNN.png"

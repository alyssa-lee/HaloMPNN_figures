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

# Same row for the whole 4,229-protein E. coli set (data/setup_ecoli.sh).  That
# set has no halophile-native counterpart -- value1 is the E. coli native and
# value2 the redesign -- so the halophile outline is dropped, and it carries no
# core_large_hydrophobic_pct yet.
python3 $METRICS/hist_combined_row.py \
  data/ecoli/HaloMPNN data/ecoli/HaloMPNN \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct \
  --no-halo \
  --nonhalo-name "E. coli native" \
  --redesign-name "HaloMPNN redesign of E. coli native" \
  -o "additional_figures/poster/hist_combined_row_ecoli_HaloMPNN.png"

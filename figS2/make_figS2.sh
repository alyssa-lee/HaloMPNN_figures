#!/usr/bin/env bash
# Figure S2 -- "Redesign of non-halophilic E. coli proteome with HaloMPNN."
#
# Two images, included one above the other in the paper (no .ai assembly):
#   hist_joint_grid_ecoli_HaloMPNN.png  native vs. HaloMPNN redesign, 4,229
#                                       E. coli proteins
#   ecoli_delta_boxplots_row.png        per-metric delta boxplots -- halophile
#                                       vs. non-halophile natural homologs
#                                       first, then redesign vs. native E. coli
#                                       for HaloMPNN, SolubleMPNN, ProteinMPNN
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/hist_joint_grid.py data/ecoli/HaloMPNN \
  --name1 native --name2 redesign --bins "30" --alt-colors --highlight-groups \
  -o "figS2/hist_joint_grid_ecoli_HaloMPNN.png" --title "HaloMPNN E. coli redesign"

python3 $METRICS/delta_boxplots_row_ecoli.py figS2/ecoli_delta_boxplots_row.png

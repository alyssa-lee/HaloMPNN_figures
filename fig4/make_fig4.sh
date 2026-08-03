#!/usr/bin/env bash
# Figure 4 -- HaloMPNN redesign of the whole 4,229-protein E. coli proteome.
#
# Builds the plot panels that are assembled in fig4.ai:
#   panels/hist_combined_row_ecoli.png  (combined row) E. coli native outline
#       with the HaloMPNN redesign filled, one panel per metric
#   panels/scatter_row_ecoli.png        (scatter row)  native (x) vs. redesign
#       (y) scatters, same metrics, tags coloured to match the row above
#   panels/delta_boxplots_row_ecoli.png (delta row)    per-metric redesign-minus-
#       native boxplots, one box per tool -- same layout as fig3's panel A.
#       The brackets compare HaloMPNN against each other tool and take their
#       stars from stats/sign_tests_ecoli.csv, so run
#           python3 bin/sign_test.py --ecoli
#       first.
#
# That set has no halophile-native counterpart -- value1 is the E. coli native
# and value2 the redesign -- so the halophile outline/row is dropped.
#
# Run ../data/setup_ecoli.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/hist_combined_row.py \
  data/ecoli/HaloMPNN data/ecoli/HaloMPNN \
  --no-halo \
  --nonhalo-name "E. coli native" --nonhalo-color "#999999" \
  --redesign-name "HaloMPNN redesign of E. coli native" \
  -o "fig4/panels/hist_combined_row_ecoli.png"

python3 $METRICS/scatter_row_ecoli.py \
  data/ecoli/HaloMPNN \
  -o "fig4/panels/scatter_row_ecoli.png"

python3 $METRICS/delta_boxplots_row_ecoli.py fig4/panels/delta_boxplots_row_ecoli.png

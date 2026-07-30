#!/usr/bin/env bash
# Not in main.pdf.  Predicted-pI histogram for the extreme halophile training
# set.  The input CSV lives on the cluster, so this only runs there.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

python3 $METRICS/hist_single.py \
  /projects/f_sdk94_1/all239/surfcore/ipc/haloextreme_pI.csv \
  --title "Predicted pI, extreme halophile training set" \
  -o additional_figures/training_set_pI/haloextreme_pI_hist.png

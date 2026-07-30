#!/usr/bin/env bash
# Figure S3 -- "HaloMPNN training curves."
#
# Redraws the accuracy and perplexity curves from the training log that ships
# with the checkpoint (../HaloMPNN_trained_model/log.txt), then copies them
# into the preprint's figs/ folder under their Figure S3 names.
#
# The training script's own accuracy.png/perplexity.png are left alongside the
# checkpoint as the raw run output; these are the paper versions, with the
# panel titles and hyperparameter dumps dropped (hyperparameters are Table S3).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
METRICS="$ROOT/bin"
DST="$ROOT/HaloMPNN_Pre_print/figs"
cd "$ROOT"

python3 $METRICS/training_curves.py \
  --accuracy-out   figS3/training_accuracy.png \
  --perplexity-out figS3/training_perplexity.png

cp figS3/training_accuracy.png   "$DST/figS3a_training_accuracy.png"
cp figS3/training_perplexity.png "$DST/figS3b_training_perplexity.png"
echo "# copied into $DST"

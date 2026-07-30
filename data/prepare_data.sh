#!/usr/bin/env bash
# Data preparation shared by every figure.  Run this once (after the
# setup_*.sh scripts have staged the raw metric CSVs) and before any of the
# make_*.sh figure scripts.
#
# Two steps:
#   1. Filter the full Paul2008 homolog set down to the 1,433 pairs that also
#      have a HaloMPNN redesign, writing them to paul2008_homologs_filtered/.
#      These are the pairs reported in the paper.
#   2. Filter every redesign set (in place) to that same 1,433-pair subset so
#      all the figures are drawn on identical proteins in identical row order.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"

# 1. full Paul2008 set -> filtered set used in the paper
python3 $METRICS/filter_pairs.py data/paul2008_homologs \
  data/redesign_vs_nonhalo/HaloMPNN/metric_isoelectric_point.csv \
  data/paul2008_homologs_filtered

# 2a. redesign_vs_nonhalo carries the shared non-halophile id in protein1.
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/filter_pairs.py data/redesign_vs_nonhalo/${name} \
    data/paul2008_homologs_filtered/metric_isoelectric_point.csv \
    data/redesign_vs_nonhalo/${name} \
    --src-key-col 0 --excluded-out data/excluded_proteins.txt
done

# 2b. redesign_vs_halo carries it in protein2 instead.
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/filter_pairs.py data/redesign_vs_halo/${name} \
    data/paul2008_homologs_filtered/metric_isoelectric_point.csv \
    data/redesign_vs_halo/${name} \
    --src-key-col 1
done

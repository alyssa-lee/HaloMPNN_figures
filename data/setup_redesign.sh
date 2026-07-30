#!/usr/bin/env bash
# Stage the redesign metric CSVs from the cluster into data/.  Runs on the
# cluster only.  Follow with data/prepare_data.sh to filter every set down to
# the shared 1,433 pairs.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

names=(ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN)
base="/projects/f_sdk94_1/all239/halo_metrics/2026-07-07/metrics"

for cmp in redesign_vs_nonhalo redesign_vs_halo; do
  pathname="${base}/${cmp}"
  for name in "${names[@]}"; do
    dst="data/${cmp}/${name}"
    mkdir -p "$dst"
    cp ${pathname}/combined/${name}/metrics/metric_isoelectric_point.csv     "$dst"/
    cp ${pathname}/surface/${name}/metrics/metric_negative_pct.csv           "$dst"/
    cp ${pathname}/surface/${name}/metrics/metric_positive_pct.csv           "$dst"/
    cp ${pathname}/surface/${name}/metrics/metric_large_hydrophobic_pct.csv  "$dst"/
    cp ${pathname}/core/${name}/metrics/metric_large_hydrophobic_pct.csv     "$dst"/metric_core_large_hydrophobic_pct.csv
    cp ${pathname}/surface/${name}/metrics/metric_hydrophobicity_score.csv   "$dst"/
  done
done

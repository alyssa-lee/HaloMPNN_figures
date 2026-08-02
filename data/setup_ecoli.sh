#!/usr/bin/env bash
# Stage the E. coli redesign metric CSVs from the cluster into data/ecoli/.
# Runs on the cluster only.  These sets are not filtered by prepare_data.sh --
# they cover the whole 4,229-protein E. coli set.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

METRICS="/projects/f_sdk94_1/all239/halo_metrics/cpos/metrics"

for name in HaloMPNN HyperMPNN ProteinMPNN SolubleMPNN; do
  dst="data/ecoli/${name}"
  mkdir -p "$dst"
  cp ${CPOS}/combined/${name}/metrics/metric_isoelectric_point.csv    "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_negative_pct.csv          "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_positive_pct.csv          "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_large_hydrophobic_pct.csv "$dst"/
  cp ${CPOS}/core/${name}/metrics/metric_core_large_hydrophobic_pct.csv    "$dst"/
done
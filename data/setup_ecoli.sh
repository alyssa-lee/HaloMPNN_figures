#!/usr/bin/env bash
# Stage the E. coli redesign metric CSVs from the cluster into data/ecoli/.
# Runs on the cluster only.  These sets are not filtered by prepare_data.sh --
# they cover the whole 4,229-protein E. coli set.
#
# NOTE: the cluster paths below still contain a directory literally named
# "fig3"; that is the layout on the cluster, unrelated to this repo's fig3/.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

CPOS="/projects/f_sdk94_1/all239/halo_metrics/cpos/metrics"
HALO="/projects/f_sdk94_1/all239/halo_metrics/fig3/metrics"

for name in ProteinMPNN SolubleMPNN; do
  dst="data/ecoli/${name}"
  mkdir -p "$dst"
  cp ${CPOS}/combined/${name}/metrics/metric_isoelectric_point.csv    "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_negative_pct.csv          "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_positive_pct.csv          "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_large_hydrophobic_pct.csv "$dst"/
  cp ${CPOS}/surface/${name}/metrics/metric_hydrophobicity_score.csv  "$dst"/
done

mkdir -p data/ecoli/HaloMPNN
model="HaloMPNN_size40K_epochs1000"
cp ${HALO}/combined/${model}/metrics/metric_isoelectric_point.csv    data/ecoli/HaloMPNN/
cp ${HALO}/surface/${model}/metrics/metric_negative_pct.csv          data/ecoli/HaloMPNN/
cp ${HALO}/surface/${model}/metrics/metric_positive_pct.csv          data/ecoli/HaloMPNN/
cp ${HALO}/surface/${model}/metrics/metric_large_hydrophobic_pct.csv data/ecoli/HaloMPNN/
cp ${HALO}/surface/${model}/metrics/metric_hydrophobicity_score.csv  data/ecoli/HaloMPNN/

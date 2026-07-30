#!/usr/bin/env bash
# Stage the Paul 2008 natural-homolog metric CSVs from the cluster into data/.
# Runs on the cluster only.  Follow with data/prepare_data.sh, which filters
# the combined set down to the 1,433 pairs reported in the paper.
#
# Per-set CSVs land in data/paul2008_per_set/ and are concatenated into the
# combined set in data/paul2008_homologs/.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

SRC="/scratch/all239/shared_HaloMPNN_data/redesign/Paul2008/metrics"
PER="data/paul2008_per_set"
ALL="data/paul2008_homologs"
mkdir -p "$PER" "$ALL"

# layer / source metric name / destination tag
for spec in "surface  negative_pct           surface_negative_pct" \
            "surface  positive_pct           surface_positive_pct" \
            "surface  large_hydrophobic_pct  surface_large_hydrophobic_pct" \
            "surface  hydrophobicity_score   surface_hydrophobicity_score" \
            "core     large_hydrophobic_pct  core_large_hydrophobic_pct" \
            "combined isoelectric_point      isoelectric_point"; do
  set -- $spec
  layer=$1 metric=$2 tag=$3
  for s in setI setII setIII setIV; do
    cp ${SRC}/${layer}/${s}/metrics/metric_${metric}.csv "$PER/Paul2008_${s}_${tag}.csv"
  done
  bash bin/combine_csvs.sh "$PER/Paul2008_all_${tag}.csv" \
    "$PER"/Paul2008_setI_${tag}.csv "$PER"/Paul2008_setII_${tag}.csv \
    "$PER"/Paul2008_setIII_${tag}.csv "$PER"/Paul2008_setIV_${tag}.csv
done

cp "$PER/Paul2008_all_isoelectric_point.csv"             "$ALL/metric_isoelectric_point.csv"
cp "$PER/Paul2008_all_surface_negative_pct.csv"          "$ALL/metric_negative_pct.csv"
cp "$PER/Paul2008_all_surface_positive_pct.csv"          "$ALL/metric_positive_pct.csv"
cp "$PER/Paul2008_all_surface_large_hydrophobic_pct.csv" "$ALL/metric_large_hydrophobic_pct.csv"
cp "$PER/Paul2008_all_surface_hydrophobicity_score.csv"  "$ALL/metric_hydrophobicity_score.csv"
cp "$PER/Paul2008_all_core_large_hydrophobic_pct.csv"    "$ALL/metric_core_large_hydrophobic_pct.csv"

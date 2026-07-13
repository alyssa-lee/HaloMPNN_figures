mkdir -p fig3
mkdir -p fig3/redesign_vs_nonhalo
mkdir -p fig3/redesign_vs_halo


# names=(ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN)
# pathname="/projects/f_sdk94_1/all239/halo_metrics/2026-07-07/metrics/redesign_vs_nonhalo"

# for name in "${names[@]}"; do
#   mkdir -p fig3/redesign_vs_nonhalo/${name}
#   cd fig3/redesign_vs_nonhalo/${name}

#   cp ${pathname}/combined/${name}/metrics/metric_isoelectric_point.csv .
#   cp ${pathname}/surface/${name}/metrics/metric_negative_pct.csv .
#   cp ${pathname}/surface/${name}/metrics/metric_positive_pct.csv .
#   cp ${pathname}/surface/${name}/metrics/metric_large_hydrophobic_pct.csv .
#   cp ${pathname}/core/${name}/metrics/metric_large_hydrophobic_pct.csv metric_core_large_hydrophobic_pct.csv
#   cp ${pathname}/surface/${name}/metrics/metric_hydrophobicity_score.csv .

#   cd ../../..
# done


names=(ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN)
pathname="/projects/f_sdk94_1/all239/halo_metrics/2026-07-07/metrics/redesign_vs_halo"

for name in "${names[@]}"; do
  mkdir -p fig3/redesign_vs_halo/${name}
  cd fig3/redesign_vs_halo/${name}

  cp ${pathname}/combined/${name}/metrics/metric_isoelectric_point.csv .
  cp ${pathname}/surface/${name}/metrics/metric_negative_pct.csv .
  cp ${pathname}/surface/${name}/metrics/metric_positive_pct.csv .
  cp ${pathname}/surface/${name}/metrics/metric_large_hydrophobic_pct.csv .
  cp ${pathname}/core/${name}/metrics/metric_large_hydrophobic_pct.csv metric_core_large_hydrophobic_pct.csv
  cp ${pathname}/surface/${name}/metrics/metric_hydrophobicity_score.csv .

  cd ../../..
done

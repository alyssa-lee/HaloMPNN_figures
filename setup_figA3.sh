# mkdir -p /projects/f_sdk94_1/all239/halo_metrics/fig3/fasta

# names=(no_membrane_default_20260630_165510 no_membrane_sizemax_default_20260630_165510 no_membrane_epochs1000_20260630_165510 no_membrane_sizemax_epochs1000_20260630_165510)

# for name in "${names[@]}"; do
#   cp /projects/f_sdk94_1/all239/output_HaloMPNN/results/FULL_20260630_162741/redesign_prev_format/redesign/${name}/ecoli/ecoli.fasta /projects/f_sdk94_1/all239/halo_metrics/fig3/fasta/halompnn_ecoli_${name}.fa
#   cp /projects/f_sdk94_1/all239/output_HaloMPNN/results/FULL_20260630_162741/redesign_prev_format/redesign/${name}/SetI_II_III_IV.fa /projects/f_sdk94_1/all239/halo_metrics/fig3/fasta/halompnn_Paul2008_${name}.fa
# done

mkdir -p fig3
mkdir -p figA3/ecoli

names=(ProteinMPNN SolubleMPNN)

for name in "${names[@]}"; do
  mkdir -p figA3/ecoli/${name}

  cp /projects/f_sdk94_1/all239/halo_metrics/cpos/metrics/combined/${name}/metrics/metric_isoelectric_point.csv figA3/ecoli/${name}
  cp /projects/f_sdk94_1/all239/halo_metrics/cpos/metrics/surface/${name}/metrics/metric_negative_pct.csv figA3/ecoli/${name}
  cp /projects/f_sdk94_1/all239/halo_metrics/cpos/metrics/surface/${name}/metrics/metric_positive_pct.csv figA3/ecoli/${name}
  cp /projects/f_sdk94_1/all239/halo_metrics/cpos/metrics/surface/${name}/metrics/metric_large_hydrophobic_pct.csv figA3/ecoli/${name}
  cp /projects/f_sdk94_1/all239/halo_metrics/cpos/metrics/surface/${name}/metrics/metric_hydrophobicity_score.csv figA3/ecoli/${name}
done

mkdir -p figA3/ecoli/HaloMPNN

cp /projects/f_sdk94_1/all239/halo_metrics/fig3/metrics/combined/HaloMPNN_size40K_epochs1000/metrics/metric_isoelectric_point.csv figA3/ecoli/HaloMPNN
cp /projects/f_sdk94_1/all239/halo_metrics/fig3/metrics/surface/HaloMPNN_size40K_epochs1000/metrics/metric_negative_pct.csv figA3/ecoli/HaloMPNN
cp /projects/f_sdk94_1/all239/halo_metrics/fig3/metrics/surface/HaloMPNN_size40K_epochs1000/metrics/metric_positive_pct.csv figA3/ecoli/HaloMPNN
cp /projects/f_sdk94_1/all239/halo_metrics/fig3/metrics/surface/HaloMPNN_size40K_epochs1000/metrics/metric_large_hydrophobic_pct.csv figA3/ecoli/HaloMPNN
cp /projects/f_sdk94_1/all239/halo_metrics/fig3/metrics/surface/HaloMPNN_size40K_epochs1000/metrics/metric_hydrophobicity_score.csv figA3/ecoli/HaloMPNN

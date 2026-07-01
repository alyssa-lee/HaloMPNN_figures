mkdir -p /projects/f_sdk94_1/all239/halo_metrics/fig3/fasta

names=(no_membrane_default_20260630_165510 no_membrane_sizemax_default_20260630_165510 no_membrane_epochs1000_20260630_165510 no_membrane_sizemax_epochs1000_20260630_165510)

for name in "${names[@]}"; do
  cp /projects/f_sdk94_1/all239/output_HaloMPNN/results/FULL_20260630_162741/redesign_prev_format/redesign/${name}/ecoli/ecoli.fasta /projects/f_sdk94_1/all239/halo_metrics/fig3/fasta/halompnn_ecoli_${name}.fa
  cp /projects/f_sdk94_1/all239/output_HaloMPNN/results/FULL_20260630_162741/redesign_prev_format/redesign/${name}/SetI_II_III_IV.fa /projects/f_sdk94_1/all239/halo_metrics/fig3/fasta/halompnn_Paul2008_${name}.fa
done


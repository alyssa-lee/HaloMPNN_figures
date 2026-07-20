# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Poster figure: combines fig2 (non-halophile vs. halophile native homologs)
# and fig3 (HaloMPNN redesign vs. non-halophile native) into a single row of
# histograms, with non-halophile/halophile native as outlines and the
# redesign as a filled histogram. Requires fig2/data and
# fig3/redesign_vs_nonhalo/HaloMPNN to already be built (figure2.sh, figure3.sh).

python3 $METRICS/hist_combined_row.py fig2/data fig3/redesign_vs_nonhalo/HaloMPNN \
  -o "poster/hist_combined_row_HaloMPNN.png"

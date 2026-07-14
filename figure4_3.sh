# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure 4 (core): a single standalone boxplot (no grid) of the core
# large-hydrophobic delta for the four redesign-vs-non-halophile-native tools.
python3 $METRICS/delta_boxplot_core.py fig4/delta_boxplot_core.png

# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure D: boxplots of per-pair deltas (value2 - value1), one row per
# comparison (non-halophile vs halophile; redesign vs non-halophile native;
# redesign vs halophilic native) and one column per metric, y-axis centred on
# zero with limits shared down each metric column.
python3 $METRICS/delta_boxplots.py figD/delta_boxplots.png

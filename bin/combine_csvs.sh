#!/usr/bin/env bash
#
# combine_csvs.sh
#
# Combines multiple CSV files that share the same header row into a single
# CSV file, writing the header only once.
#
# Usage:
#   ./combine_csvs.sh <output_file> <input1.csv> <input2.csv> [input3.csv ...]
#
# Examples:
#   ./combine_csvs.sh combined.csv a.csv b.csv c.csv
#   ./combine_csvs.sh combined.csv data/*.csv
#
# Notes:
#   - Assumes all input CSVs have an identical header row
#     (e.g. protein1,protein2,value1,value2,value2 - value1)
#   - Only the header from the FIRST file is kept; headers from
#     subsequent files are stripped out.
#   - Files are combined in the order given on the command line.

set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: $0 <output_file> <input1.csv> [input2.csv ...]" >&2
    exit 1
fi

OUTPUT_FILE="$1"
shift
FILES=("$@")

for f in "${FILES[@]}"; do
    if [[ ! -f "$f" ]]; then
        echo "Error: file '$f' does not exist" >&2
        exit 1
    fi
done

echo "Combining ${#FILES[@]} file(s):"
printf '  %s\n' "${FILES[@]}"

# Write header from the first file
head -n 1 "${FILES[0]}" > "$OUTPUT_FILE"

# Append data rows (skip header line) from every file
for f in "${FILES[@]}"; do
    tail -n +2 "$f" >> "$OUTPUT_FILE"
done

TOTAL_ROWS=$(($(wc -l < "$OUTPUT_FILE") - 1))
echo "Done. Combined ${#FILES[@]} files into '$OUTPUT_FILE' ($TOTAL_ROWS data rows)."
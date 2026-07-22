"""Generate a SPAST substitution matrix for natural halophile vs. non-halophile
orthologs (the original Paul et al. 2008 comparison), combining Sets I-IV.

Unlike the MPNN redesigns (same backbone/length as native, so aligned by
construction), natural halophile/non-halophile orthologs differ in length and
need an explicit alignment. ``redesign/align/set{I,II,III,IV}_{nonhalophile,
halophile}.aligned.fasta`` already hold these alignments (gapped, equal length
per pair, matched by record order within each set); this script just
concatenates the four sets and builds the directional (non-halophile ->
halophile) substitution matrix, writing the same matrix/substitution outputs
as ``run_spast.py`` so it drops into the same downstream figures.

The starting methionine of the non-halophile protein is excluded from the
analysis. Some alignments have a leading gap in the non-halophile sequence
(an N-terminal insertion in the halophile ortholog), so the excluded column
is the *first non-gap* column of the non-halophile sequence, not always
index 0.
"""

from __future__ import annotations

import os

from spast import (
    AlignedPair,
    build_matrix,
    rank_substitutions,
    write_matrix_csv,
    write_substitution_csv,
    write_substitution_txt,
)

SETS = ["I", "II", "III", "IV"]
ALIGN_DIR = "redesign/align"
LABEL = "Halophile"
OUT_DIR = "redesign/spast_matrices"
TOP = 20
MIN_FORWARD = 1


def read_fasta(path: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(buf)))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        records.append((name, "".join(buf)))
    return records


def first_residue_column(aligned_seq: str) -> int:
    """Index of the first non-gap column (the native start methionine)."""
    for i, ch in enumerate(aligned_seq):
        if ch != "-":
            return i
    raise ValueError("aligned sequence is all gaps")


def load_pairs() -> list[AlignedPair]:
    pairs: list[AlignedPair] = []
    for s in SETS:
        nh = read_fasta(os.path.join(ALIGN_DIR, f"set{s}_nonhalophile.aligned.fasta"))
        h = read_fasta(os.path.join(ALIGN_DIR, f"set{s}_halophile.aligned.fasta"))
        if len(nh) != len(h):
            raise ValueError(f"set{s}: {len(nh)} non-halophile vs {len(h)} halophile records")
        for (n_name, n_seq), (h_name, h_seq) in zip(nh, h):
            if len(n_seq) != len(h_seq):
                raise ValueError(
                    f"set{s}: alignment length mismatch for {n_name}/{h_name}: "
                    f"{len(n_seq)} vs {len(h_seq)}"
                )
            # drop the column holding the non-halophile's starting methionine
            col = first_residue_column(n_seq)
            n_seq = n_seq[:col] + n_seq[col + 1:]
            h_seq = h_seq[:col] + h_seq[col + 1:]
            pairs.append(AlignedPair(name=n_name, non_halophile=n_seq, halophile=h_seq))
    return pairs


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    pairs = load_pairs()
    matrix = build_matrix(pairs)

    matrix_path = os.path.join(OUT_DIR, f"{LABEL}_vs_native_matrix.csv")
    write_matrix_csv(matrix.counts, matrix_path)

    rk = rank_substitutions(matrix.counts, top=TOP, min_forward=MIN_FORWARD)
    csv_path = os.path.join(OUT_DIR, f"{LABEL}_vs_native_substitutions.csv")
    txt_path = os.path.join(OUT_DIR, f"{LABEL}_vs_native_substitutions.txt")
    write_substitution_csv(rk, csv_path, "native", LABEL)
    write_substitution_txt(rk, txt_path, "native", LABEL, matrix.counts)

    print(
        f"{LABEL}: {len(pairs)} ortholog pairs, {matrix.columns_counted} columns counted, "
        f"{matrix.columns_skipped} skipped, "
        f"{matrix.substitutions()} substitutions -> "
        f"{matrix_path}, {csv_path}, {txt_path}"
    )


if __name__ == "__main__":
    main()

"""Surface/core split of the natural halophile vs. non-halophile SPAST matrix.

Same comparison as ``run_spast_natural.py`` (Sets I-IV, non-halophile ->
halophile orthologs from ``redesign/align/``), but each aligned column is
further split into "surface" or "core" using the per-protein classification
in ``{SURFCORE_DIR}/{protein_id}.surfcore.json`` (see ``run_spast_surfcore.py``
for the redesign-side version; boundary residues are likewise collapsed into
core).

Unlike the redesign case, the non-halophile sequence here is *gapped* (it's
an alignment column, not a 1:1 backbone position), so surfcore positions
(1-indexed into the ungapped native protein) are mapped to alignment columns
before classifying.

Surface/core designations always come from the non-halophile (native)
protein's classification, and position 1 (its starting methionine) is
excluded from the analysis.

Proteins with no ``{protein_id}.surfcore.json`` file are skipped entirely
(not an error); their IDs are written to
``{OUT_DIR}/{LABEL}_missing_surfcore.txt``.
"""

from __future__ import annotations

import json
import os

from spast import (
    SubstitutionMatrix,
    rank_substitutions,
    write_matrix_csv,
    write_substitution_csv,
    write_substitution_txt,
)

SETS = ["I", "II", "III", "IV"]
ALIGN_DIR = "redesign/align"
LABEL = "Halophile"
SURFCORE_DIR = "/scratch/all239/shared_HaloMPNN_data/redesign/Paul2008/surfcore"
OUT_DIR = "redesign/spast_matrices/surfcore"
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


def load_classification(protein_id: str, seq_length: int) -> list[str] | None:
    """Return a length-``seq_length`` list of "surface"/"core" labels, 1-indexed.

    Returns ``None`` if the protein has no surfcore JSON (caller should skip it)."""
    path = os.path.join(SURFCORE_DIR, f"{protein_id}.surfcore.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        data = json.load(fh)

    if data["length"] != seq_length:
        raise ValueError(
            f"{protein_id}: surfcore length {data['length']} != ungapped sequence length {seq_length}"
        )

    surface = set(data["surface_positions"])
    core = set(data["core_positions"])  # boundary_positions already included

    labels: list[str | None] = [None] * (seq_length + 1)  # 1-indexed
    for pos in surface:
        labels[pos] = "surface"
    for pos in core:
        labels[pos] = "core"
    return labels


def ungapped_position_to_column(aligned_seq: str) -> dict[int, int]:
    """Map 1-indexed ungapped position -> 0-indexed column in ``aligned_seq``."""
    mapping: dict[int, int] = {}
    ungapped_pos = 0
    for col, ch in enumerate(aligned_seq):
        if ch != "-":
            ungapped_pos += 1
            mapping[ungapped_pos] = col
    return mapping


def load_pairs() -> list[tuple[str, str, str]]:
    """Return (protein_id, aligned_non_halophile, aligned_halophile) triples."""
    pairs = []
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
            pairs.append((n_name, n_seq, h_seq))
    return pairs


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    pairs = load_pairs()

    matrices = {
        "surface": SubstitutionMatrix(),
        "core": SubstitutionMatrix(),
    }

    missing_surfcore: list[str] = []

    for protein_id, n_seq, h_seq in pairs:
        pos_to_col = ungapped_position_to_column(n_seq)
        seq_length = len(pos_to_col)
        labels = load_classification(protein_id, seq_length)

        if labels is None:
            missing_surfcore.append(protein_id)
            continue

        for ungapped_pos, col in pos_to_col.items():
            if ungapped_pos == 1:
                continue  # drop the starting methionine from the analysis
            label = labels[ungapped_pos]
            if label in matrices:
                matrices[label].add_column(n_seq[col], h_seq[col])
            # positions with no classification are silently skipped

    if missing_surfcore:
        missing_path = os.path.join(OUT_DIR, f"{LABEL}_missing_surfcore.txt")
        with open(missing_path, "w") as fh:
            fh.write("\n".join(missing_surfcore) + "\n")
        print(
            f"# {len(missing_surfcore)} protein(s) had no surfcore JSON, "
            f"skipped -> {missing_path}"
        )

    for label, matrix in matrices.items():
        matrix_path = os.path.join(OUT_DIR, f"{LABEL}_vs_native_{label}_matrix.csv")
        write_matrix_csv(matrix.counts, matrix_path)

        rk = rank_substitutions(matrix.counts, top=TOP, min_forward=MIN_FORWARD)
        csv_path = os.path.join(OUT_DIR, f"{LABEL}_vs_native_{label}_substitutions.csv")
        txt_path = os.path.join(OUT_DIR, f"{LABEL}_vs_native_{label}_substitutions.txt")
        write_substitution_csv(rk, csv_path, "native", LABEL)
        write_substitution_txt(rk, txt_path, "native", LABEL, matrix.counts)

        print(
            f"{LABEL} [{label}]: {matrix.columns_counted} columns counted, "
            f"{matrix.columns_skipped} skipped, "
            f"{matrix.substitutions()} substitutions -> "
            f"{matrix_path}, {csv_path}, {txt_path}"
        )


if __name__ == "__main__":
    main()

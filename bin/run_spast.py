"""Generate SPAST substitution matrices for each redesign model vs. native.

For each of HaloMPNN, HyperMPNN, SolubleMPNN, ProteinMPNN, pairs the redesigned
sequence with the corresponding native (non-halophile) sequence by matching
FASTA record order/ID, then accumulates a directional 20x20 substitution
matrix (native -> redesign) and writes it out as TSV.
"""

from __future__ import annotations

import os

from spast import AlignedPair, build_matrix

NATIVE_FASTA = "redesign/native/setI_II_III_IV_nonhalophile_filtered.fa"
MODELS = ["HaloMPNN", "HyperMPNN", "SolubleMPNN", "ProteinMPNN"]
OUT_DIR = "redesign/spast_matrices"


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


def main() -> None:
    native = read_fasta(NATIVE_FASTA)
    os.makedirs(OUT_DIR, exist_ok=True)

    for model in MODELS:
        redesign_path = f"redesign/{model}/SetI_II_III_IV_ordered.fasta"
        redesign = read_fasta(redesign_path)

        if len(redesign) != len(native):
            raise ValueError(
                f"{model}: {len(redesign)} redesigned records vs {len(native)} native"
            )

        pairs = []
        for (n_name, n_seq), (r_name, r_seq) in zip(native, redesign):
            if n_name != r_name:
                raise ValueError(f"{model}: ID mismatch {n_name} vs {r_name}")
            if len(n_seq) != len(r_seq):
                raise ValueError(
                    f"{model}: length mismatch for {n_name}: "
                    f"{len(n_seq)} vs {len(r_seq)}"
                )
            pairs.append(AlignedPair(name=n_name, non_halophile=n_seq, halophile=r_seq))

        matrix = build_matrix(pairs)
        out_path = os.path.join(OUT_DIR, f"{model}_vs_native.tsv")
        with open(out_path, "w") as fh:
            fh.write(matrix.to_tsv())

        print(
            f"{model}: {matrix.columns_counted} columns counted, "
            f"{matrix.columns_skipped} skipped, "
            f"{matrix.substitutions()} substitutions -> {out_path}"
        )


if __name__ == "__main__":
    main()

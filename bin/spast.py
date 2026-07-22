"""SPAST -- Substitution Pattern Analysis.

A modern, dependency-free reimplementation of the in-house C++ "SPAST" tool
described in Paul et al. (2008), *Genome Biology* 9:R70, "Molecular signature
of hypersaline adaptation: insights from genome and proteome composition of
halophilic prokaryotes".

The original tool walked each column of an alignment of orthologous proteins
and accumulated the observed amino-acid replacements into a 20x20 matrix.  By
fixing the *direction* of comparison (non-halophile -> halophile) the matrix
becomes asymmetric, and that asymmetry is the molecular signature: positions
that are, say, lysine (K) in the non-halophile but aspartate (D)/glutamate (E)
in the halophile pile up on one side of the diagonal.

This module reproduces that idea with explicit, testable semantics:

* a column contributes a count `M[src][dst]` where `src` is the residue in the
  non-halophile sequence and `dst` is the residue in the halophile sequence;
* columns with a gap or a non-standard residue on either side are ignored;
* diagonal entries (no change) are counted too, so the matrix doubles as the
  joint residue-identity table -- callers can ignore the diagonal when they
  only care about substitutions.

Nothing here depends on numpy/pandas so it runs anywhere Python 3 does; a
`to_numpy()` helper is provided for downstream analysis when numpy is present.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from typing import Iterable, Iterator, Mapping

# The 20 standard amino acids, in a fixed order so matrix indices are stable.
AMINO_ACIDS: tuple[str, ...] = tuple("ARNDCQEGHILKMFPSTWYV")
AA_INDEX: Mapping[str, int] = {aa: i for i, aa in enumerate(AMINO_ACIDS)}

# Residue groups used by the paper's interpretation of the signature.
ACIDIC = frozenset("DE")
BASIC = frozenset("KRH")
GAP_CHARS = frozenset("-.")


@dataclass
class SubstitutionMatrix:
    """A directional 20x20 amino-acid replacement matrix.

    ``counts[i][j]`` is the number of alignment columns where the *source*
    (non-halophile) residue was ``AMINO_ACIDS[i]`` and the *target*
    (halophile) residue was ``AMINO_ACIDS[j]``.
    """

    counts: list[list[int]] = field(
        default_factory=lambda: [[0] * len(AMINO_ACIDS) for _ in AMINO_ACIDS]
    )
    columns_counted: int = 0
    columns_skipped: int = 0

    # -- accumulation ----------------------------------------------------
    def add_column(self, src: str, dst: str) -> bool:
        """Tally one aligned column. Returns True if it was counted."""
        i = AA_INDEX.get(src.upper())
        j = AA_INDEX.get(dst.upper())
        if i is None or j is None:
            self.columns_skipped += 1
            return False
        self.counts[i][j] += 1
        self.columns_counted += 1
        return True

    def add_pair(self, source_seq: str, target_seq: str) -> "SubstitutionMatrix":
        """Add every column of one aligned ortholog pair.

        ``source_seq`` is the non-halophile, ``target_seq`` the halophile.
        The two strings must already be aligned (equal length).
        """
        if len(source_seq) != len(target_seq):
            raise ValueError(
                f"aligned sequences differ in length: "
                f"{len(source_seq)} vs {len(target_seq)}"
            )
        for src, dst in zip(source_seq, target_seq):
            self.add_column(src, dst)
        return self

    def merge(self, other: "SubstitutionMatrix") -> "SubstitutionMatrix":
        for i in range(len(AMINO_ACIDS)):
            for j in range(len(AMINO_ACIDS)):
                self.counts[i][j] += other.counts[i][j]
        self.columns_counted += other.columns_counted
        self.columns_skipped += other.columns_skipped
        return self

    # -- accessors -------------------------------------------------------
    def get(self, src: str, dst: str) -> int:
        return self.counts[AA_INDEX[src.upper()]][AA_INDEX[dst.upper()]]

    @property
    def total(self) -> int:
        return self.columns_counted

    def row_total(self, aa: str) -> int:
        return sum(self.counts[AA_INDEX[aa.upper()]])

    def col_total(self, aa: str) -> int:
        j = AA_INDEX[aa.upper()]
        return sum(row[j] for row in self.counts)

    def substitutions(self) -> int:
        """Number of counted columns where the residue actually changed."""
        return sum(
            self.counts[i][j]
            for i in range(len(AMINO_ACIDS))
            for j in range(len(AMINO_ACIDS))
            if i != j
        )

    # -- normalisation ---------------------------------------------------
    def conditional(self) -> list[list[float]]:
        """Row-normalised matrix: P(target = j | source = i)."""
        out: list[list[float]] = []
        for row in self.counts:
            s = sum(row)
            out.append([c / s if s else 0.0 for c in row])
        return out

    def substitution_rates(self) -> list[list[float]]:
        """Off-diagonal row-normalised rates: P(target = j | source = i, changed)."""
        out: list[list[float]] = []
        for i, row in enumerate(self.counts):
            s = sum(c for j, c in enumerate(row) if j != i)
            out.append(
                [0.0 if j == i or not s else row[j] / s for j in range(len(row))]
            )
        return out

    # -- interop ---------------------------------------------------------
    def to_numpy(self):  # pragma: no cover - optional dependency
        import numpy as np

        return np.array(self.counts, dtype=float)

    def to_tsv(self) -> str:
        header = "src\\dst\t" + "\t".join(AMINO_ACIDS)
        lines = [header]
        for i, aa in enumerate(AMINO_ACIDS):
            lines.append(aa + "\t" + "\t".join(str(c) for c in self.counts[i]))
        return "\n".join(lines) + "\n"

    @classmethod
    def from_tsv(cls, path: str) -> "SubstitutionMatrix":
        """Load a matrix previously written by :meth:`to_tsv`."""
        m = cls()
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")[1:]
            col_idx = [AA_INDEX[a] for a in header]
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                i = AA_INDEX[parts[0]]
                for k, val in enumerate(parts[1:]):
                    m.counts[i][col_idx[k]] = int(val)
        m.columns_counted = sum(sum(r) for r in m.counts)
        return m


@dataclass
class ResidueFlux:
    """Net directional flux of one amino acid, non-halophile -> halophile."""

    amino_acid: str
    gained: int  # columns where halophile has it but non-halophile did not
    lost: int  # columns where non-halophile had it but halophile did not
    conserved: int  # columns where both have it

    @property
    def net(self) -> int:
        return self.gained - self.lost


def residue_flux(matrix: SubstitutionMatrix) -> dict[str, ResidueFlux]:
    """Per-residue gain/loss/net flux from the directional matrix.

    A *gain* for residue X is a column where the halophile has X but the
    non-halophile had something else (off-diagonal column sum into X).  A
    *loss* is the reverse (off-diagonal row sum out of X).  ``net > 0`` means
    the residue is enriched in the halophile -- the headline result of the
    paper for the acidic residues D and E.
    """
    flux: dict[str, ResidueFlux] = {}
    for aa in AMINO_ACIDS:
        i = AA_INDEX[aa]
        lost = sum(c for j, c in enumerate(matrix.counts[i]) if j != i)
        gained = sum(matrix.counts[k][i] for k in range(len(AMINO_ACIDS)) if k != i)
        flux[aa] = ResidueFlux(aa, gained=gained, lost=lost, conserved=matrix.counts[i][i])
    return flux


def acidic_enrichment(matrix: SubstitutionMatrix) -> dict[str, float | int]:
    """Summary of the acidic-residue signal the paper highlights.

    Returns net flux into acidic (D,E) and out of basic (K,R,H) residues, plus
    the fraction of all substitutions that increase acidity.
    """
    flux = residue_flux(matrix)
    acidic_net = sum(flux[a].net for a in ACIDIC)
    basic_net = sum(flux[a].net for a in BASIC)

    gained_acidic = 0
    subs = 0
    for i, src in enumerate(AMINO_ACIDS):
        for j, dst in enumerate(AMINO_ACIDS):
            if i == j:
                continue
            n = matrix.counts[i][j]
            subs += n
            # a substitution that introduces an acidic residue not present before
            if dst in ACIDIC and src not in ACIDIC:
                gained_acidic += n
    return {
        "acidic_net_flux": acidic_net,
        "basic_net_flux": basic_net,
        "substitutions": subs,
        "frac_subs_gaining_acidic": (gained_acidic / subs) if subs else 0.0,
    }


@dataclass
class PairReplacement:
    """Directional replacement statistics for one ordered amino-acid pair.

    ``src -> dst`` is the *forward* direction (a non-halophile ``src`` residue
    replaced by a halophile ``dst`` residue); the *backward* count is the
    mirror entry ``dst -> src`` of the matrix.
    """

    src: str
    dst: str
    forward: int  # M[src][dst]
    backward: int  # M[dst][src]

    @property
    def difference(self) -> int:
        return self.forward - self.backward

    @property
    def ratio(self) -> float:
        return self.forward / self.backward if self.backward else float("inf")


def n_substitutions(counts: list[list[int]]) -> int:
    """Number of off-diagonal (changed) columns in a raw counts matrix."""
    return sum(
        counts[i][j]
        for i in range(len(counts))
        for j in range(len(counts[i]))
        if i != j
    )


def oriented_pairs(counts: list[list[int]], min_forward: int = 1) -> list[PairReplacement]:
    """Build one :class:`PairReplacement` per unordered amino-acid pair.

    For every unordered pair {X, Y} the dominant direction (larger flow) is
    reported once as ``forward``, with the mirror count as ``backward``.
    ``min_forward`` filters out low-count pairs; the diagonal is always
    excluded.
    """
    pairs: list[PairReplacement] = []
    n_aa = len(AMINO_ACIDS)
    for i in range(n_aa):
        for j in range(i + 1, n_aa):
            fwd_ij = counts[i][j]
            fwd_ji = counts[j][i]
            # orient each unordered pair so the larger flow is "forward"
            if fwd_ij >= fwd_ji:
                src, dst, fwd, bwd = AMINO_ACIDS[i], AMINO_ACIDS[j], fwd_ij, fwd_ji
            else:
                src, dst, fwd, bwd = AMINO_ACIDS[j], AMINO_ACIDS[i], fwd_ji, fwd_ij
            if fwd < min_forward:
                continue
            pairs.append(PairReplacement(src, dst, fwd, bwd))
    return pairs


def top_pairs(
    matrix: SubstitutionMatrix,
    n: int = 20,
    by: str = "difference",
    min_forward: int = 1,
) -> list[PairReplacement]:
    """Rank ordered amino-acid pairs by forward-vs-backward replacement bias.

    Reproduces the ranking behind Table 3 of Paul et al. (2008): for every
    unordered pair {X, Y} the dominant direction is reported once, ranked by
    either the *difference* (forward - backward) or the *ratio*
    (forward / backward) of replacement counts.

    ``by``:
        ``"difference"`` -- sort by forward - backward (descending).
        ``"ratio"``      -- sort by forward / backward (descending).
    ``min_forward`` filters out low-count pairs (important for the ratio
    ranking, where a single 1-vs-0 pair would otherwise give an infinite
    ratio); the diagonal is always excluded.
    """
    if by not in ("difference", "ratio"):
        raise ValueError("by must be 'difference' or 'ratio'")
    pairs = oriented_pairs(matrix.counts, min_forward)
    if by == "difference":
        pairs.sort(key=lambda p: (p.difference, p.ratio), reverse=True)
    else:
        pairs.sort(key=lambda p: (p.ratio, p.difference), reverse=True)
    return pairs[:n]


# --------------------------------------------------------------------------
# High-level entry points
# --------------------------------------------------------------------------

@dataclass
class AlignedPair:
    """One aligned ortholog pair, with the direction made explicit."""

    name: str
    non_halophile: str  # source / reference, aligned
    halophile: str  # target, aligned


def build_matrix(pairs: Iterable[AlignedPair]) -> SubstitutionMatrix:
    """Build the SPAST matrix from an iterable of aligned ortholog pairs."""
    matrix = SubstitutionMatrix()
    for pair in pairs:
        matrix.add_pair(pair.non_halophile, pair.halophile)
    return matrix


def iter_aligned_pairs_from_dir(
    directory: str, halophile_first: bool = False
) -> Iterator[AlignedPair]:
    """Yield aligned pairs from a directory of two-sequence aligned-FASTA files.

    Each ``*.aln`` / ``*.fasta`` file is expected to hold exactly two aligned
    records.  By convention the non-halophile is the first record; set
    ``halophile_first=True`` to flip that.
    """
    import os

    from .align import read_fasta  # local import to avoid hard dependency cycles

    for fname in sorted(os.listdir(directory)):
        if not fname.endswith((".aln", ".fasta", ".fa", ".afa")):
            continue
        path = os.path.join(directory, fname)
        records = list(read_fasta(path))
        if len(records) != 2:
            raise ValueError(f"{path}: expected 2 records, found {len(records)}")
        (h_name, h_seq), (n_name, n_seq) = (
            (records[0], records[1]) if halophile_first else (records[1], records[0])
        )
        yield AlignedPair(
            name=os.path.splitext(fname)[0],
            non_halophile=n_seq,
            halophile=h_seq,
        )


# --------------------------------------------------------------------------
# Output writers
# --------------------------------------------------------------------------

def write_matrix_csv(counts: list[list[int]], path: str) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["src\\dst", *AMINO_ACIDS])
        for i, aa in enumerate(AMINO_ACIDS):
            w.writerow([aa, *counts[i]])


def rank_substitutions(
    counts: list[list[int]], top: int, min_forward: int
) -> dict:
    """Rank the Table-3 substitution pairs, splitting off infinite-ratio ones.

    Pairs with a finite ratio are ranked two ways (by difference and by ratio).
    Pairs with an infinite ratio -- the dominant direction was never reversed --
    are kept separate so callers can place them in an appendix.  ``top`` (when
    > 0) truncates each ranking; the full-finite rank maps are also returned so
    the union of both top lists can be re-ordered consistently.
    """
    pairs = oriented_pairs(counts, min_forward)
    finite = [p for p in pairs if p.backward > 0]
    infinite = sorted((p for p in pairs if p.backward == 0),
                      key=lambda p: p.forward, reverse=True)

    by_diff = sorted(finite, key=lambda p: (p.difference, p.ratio), reverse=True)
    by_ratio = sorted(finite, key=lambda p: (p.ratio, p.difference), reverse=True)
    rank_diff = {id(p): r for r, p in enumerate(by_diff, 1)}
    rank_ratio = {id(p): r for r, p in enumerate(by_ratio, 1)}

    if top and top > 0:
        by_diff, by_ratio, infinite = by_diff[:top], by_ratio[:top], infinite[:top]
    return {
        "by_diff": by_diff, "by_ratio": by_ratio,
        "rank_diff": rank_diff, "rank_ratio": rank_ratio, "infinite": infinite,
    }


def write_substitution_csv(rk: dict, path: str, name1: str, name2: str) -> tuple[int, int]:
    """Write the substitution table as CSV, with an infinite-ratio appendix.

    The main table is the union of the top-by-difference and top-by-ratio pairs,
    ordered by their difference rank.  Returns ``(n_main, n_appendix)``.
    """
    rank_diff, rank_ratio = rk["rank_diff"], rk["rank_ratio"]
    union: dict[int, PairReplacement] = {id(p): p for p in rk["by_diff"]}
    for p in rk["by_ratio"]:
        union.setdefault(id(p), p)
    main = sorted(union.values(), key=lambda p: rank_diff[id(p)])
    infinite = rk["infinite"]

    fwd_col = f"{name1} -> {name2}"
    bwd_col = f"{name2} -> {name1}"
    header = ["rank_by_difference", "rank_by_ratio", "source_aa", "target_aa",
              fwd_col, bwd_col, "difference", "ratio"]

    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for p in main:
            w.writerow([
                rank_diff[id(p)], rank_ratio[id(p)], p.src, p.dst,
                p.forward, p.backward, p.difference, round(p.ratio, 4),
            ])
        # Appendix: infinite-ratio pairs (no reverse replacement observed).
        w.writerow([])
        w.writerow([f"# APPENDIX: substitutions with infinite ratio "
                    f"(no {name2} -> {name1} replacement observed); "
                    f"rank_by_difference column holds the rank by forward count"])
        w.writerow(header)
        for rank, p in enumerate(infinite, 1):
            w.writerow([rank, "", p.src, p.dst,
                        p.forward, p.backward, p.difference, "inf"])
    return len(main), len(infinite)


def write_all_pairs_csv(
    counts: list[list[int]], path: str, name1: str, name2: str, min_forward: int
) -> int:
    """Write every oriented amino-acid pair (no top-N truncation) as CSV.

    Unlike :func:`write_substitution_csv`, this is a single flat ranking (by
    difference, ratio as tiebreaker) over *all* pairs, finite and infinite
    ratio alike -- infinite-ratio pairs sort as if ratio were +inf. Useful as
    a complete reference alongside the curated top-N table.
    """
    pairs = oriented_pairs(counts, min_forward)
    pairs.sort(key=lambda p: (p.difference, p.ratio), reverse=True)

    fwd_col = f"{name1} -> {name2}"
    bwd_col = f"{name2} -> {name1}"
    header = ["rank_by_difference", "source_aa", "target_aa",
              fwd_col, bwd_col, "difference", "ratio"]

    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for rank, p in enumerate(pairs, 1):
            ratio = "inf" if p.backward == 0 else round(p.ratio, 4)
            w.writerow([rank, p.src, p.dst, p.forward, p.backward, p.difference, ratio])
    return len(pairs)


def write_substitution_txt(
    rk: dict, path: str, name1: str, name2: str, counts: list[list[int]]
) -> None:
    """Write a human-readable, aligned plain-text version of the table."""
    by_diff, by_ratio, infinite = rk["by_diff"], rk["by_ratio"], rk["infinite"]
    n_cols = sum(sum(r) for r in counts)

    title = (f"Substitution table: {name1} -> {name2}\n"
             f"Top amino-acid pairs by forward-vs-backward replacement "
             f"difference and ratio\n"
             f"(forward = {name1} -> {name2}; backward = {name2} -> {name1}; "
             f"{n_substitutions(counts)} substitutions over {n_cols} columns).")
    lines = [title, ""]
    lines.append(f"{'rank':>4}  {'by DIFFERENCE':<26}{'':3}{'by RATIO':<26}")
    lines.append(f"{'':>4}  {'pair    fwd  bwd   diff':<26}{'':3}"
                 f"{'pair    fwd  bwd  ratio':<26}")
    for k in range(max(len(by_diff), len(by_ratio))):
        left = right = ""
        if k < len(by_diff):
            p = by_diff[k]
            left = f"{p.src}->{p.dst}  {p.forward:>4} {p.backward:>4} {p.difference:>+6}"
        if k < len(by_ratio):
            p = by_ratio[k]
            right = f"{p.src}->{p.dst}  {p.forward:>4} {p.backward:>4} {p.ratio:>6.2f}"
        lines.append(f"{k + 1:>4}  {left:<26}{'':3}{right:<26}")

    lines.append("")
    head = (f"Appendix: substitutions with infinite ratio "
            f"(no {name2} -> {name1} replacement observed)")
    lines.append(head)
    lines.append("-" * len(head))
    if infinite:
        lines.append(f"{'rank':>4}  {'pair':<8}{'fwd':>5}{'bwd':>5}{'ratio':>7}")
        for rank, p in enumerate(infinite, 1):
            lines.append(f"{rank:>4}  {p.src + '->' + p.dst:<8}"
                         f"{p.forward:>5}{p.backward:>5}{'inf':>7}")
    else:
        lines.append("(none)")

    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")

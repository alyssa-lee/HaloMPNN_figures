# Methods — statistical comparison of sequence properties

## Sequence properties

Each designed or native sequence was characterised by six properties: isoelectric
point (pI), percentage of negatively charged residues, percentage of positively
charged residues, percentage of large hydrophobic residues at the surface,
percentage of large hydrophobic residues in the core, and a surface
hydrophobicity score. <!-- TODO: state the definitions actually used — which
residues count as "large hydrophobic", the SASA cutoff separating core from
surface, the hydrophobicity scale behind the surface hydrophobicity score, and
the software used to compute pI. These are upstream of this repository. -->

## Comparisons

All comparisons are paired: each observation is a single protein, and the two
values being compared are two properties of that same protein (or of two
sequences derived from it). Three families of comparison were made.

First, natural non-halophilic proteins were compared with their halophilic
homologs. Second, each non-halophilic protein was compared with its redesign by
each of four inverse-folding models (HaloMPNN, SolubleMPNN, ProteinMPNN,
HyperMPNN), and separately with the native halophilic homolog of that protein.
Third, the redesigns themselves were compared between models, for all six
pairs of the four models, using the redesigns of the same non-halophilic
starting structures. Because every model redesigned the same set of proteins in
the same order, these between-model comparisons remain fully paired; pairing was
verified by requiring the protein identifiers of the two sets to match
row-for-row before testing.

This gives 15 comparison sets of 6 properties each, or 90 tests in total. Each
test used 1143–1433 protein pairs (n varies only because tied pairs are dropped,
see below).

## Sign test

Differences were assessed with the two-sided paired sign test, a nonparametric
test that makes no assumption about the shape or symmetry of the distribution of
differences. For each protein the difference between the two values was taken
and its sign recorded. Pairs with a difference of exactly zero (ties) were
discarded, and the number of positive differences was tested against a binomial
distribution with n equal to the number of non-tied pairs and p = 0.5, the
proportion expected if the two conditions did not differ. Tied pairs were
frequent for the compositional percentages, where short proteins can give
identical values, and rare for pI and the hydrophobicity score.

The sign test was chosen over the paired t-test because several of the
properties are bounded percentages with strongly skewed difference
distributions, and over the Wilcoxon signed-rank test because the latter assumes
a symmetric difference distribution, which does not hold here. The cost is
statistical power: the sign test uses only the direction of each change and not
its magnitude. Effect sizes are therefore reported separately as the difference
in group means, alongside the mean, median and standard deviation of each set of
values.

## Multiple-testing correction

p-values were corrected for multiple testing with the Benjamini–Hochberg
procedure controlling the false discovery rate, applied once across all 90 tests
as a single family. Significance is reported on the corrected q-value, with
q < 0.05 (\*), q < 0.01 (\*\*) and q < 0.001 (\*\*\*). Grouping of tests in the
results tables and figures is presentational only and does not reflect separate
correction families.

## Availability

The analysis is implemented in `bin/sign_test.py`, which reads the paired
per-protein source data underlying each figure and writes the full test table
(`stats/sign_tests.csv`, `stats/sign_tests.txt`), the per-group summary
statistics (`stats/value_summary.csv`) and the mean differences
(`stats/value_diffs.csv`). Tests use `scipy.stats.binomtest`.

# HaloMPNN figures

Figure sources for the HaloMPNN preprint. One folder per figure in
`HaloMPNN_Pre_print/main.pdf`, named after the figure it produces; anything not
in the paper lives under `additional_figures/`.

## Figures in main.pdf

| Folder  | Figure | Assembled file | Contents |
|---------|--------|----------------|----------|
| `fig1/`  | Figure 1  | `fig1.ai` → `fig1.pdf`  | Dataset curation, training and evaluation schematic (hand-drawn) |
| `fig2/`  | Figure 2  | `fig2.ai` → `fig2.pdf`  | Natural halophilic vs. non-halophilic properties; `make_fig2.sh` builds panels A–C into `panels/`, D–E are PyMOL/APBS renders |
| `fig3/`  | Figure 3  | `fig3.ai` → `fig3.pdf`  | Model comparison; `make_fig3.sh` builds panel A into `panels/`, panels B–D come from `bin/spast_figures.py` |
| `figS1/` | Figure S1 | `pIDistribution.png`    | HaloDom predicted-pI distributions, from `analyze_halogenes.ipynb` |
| `figS2/` | Figure S2 | two PNGs, included directly | *E. coli* redesign; built by `make_figS2.sh` |
| `figS3/` | Figure S3 | two PNGs, included directly | HaloMPNN training curves; `make_figS3.sh` copies them from `HaloMPNN_trained_model/` |

The copies the paper actually compiles against live in
`HaloMPNN_Pre_print/figs/` under the same names (`fig1.pdf`, `fig2.pdf`,
`fig3.pdf`, `figS1_pI_distribution.png`, `figS2a_…`, `figS2b_…`, `figS3a_…`,
`figS3b_…`). After rebuilding a figure here, copy it over and re-run
`latexmk` in `HaloMPNN_Pre_print/`.

## Source data

| Folder | Contents |
|--------|----------|
| `data/paul2008_homologs/` | All halophile/non-halophile homolog pairs from the Paul 2008 species sets |
| `data/paul2008_homologs_filtered/` | The 1,433 pairs reported in the paper (those with a HaloMPNN redesign) |
| `data/paul2008_per_set/` | Per-set CSVs that are concatenated into the combined set |
| `data/redesign_vs_nonhalo/<Model>/` | Each model's redesign vs. the non-halophilic native |
| `data/redesign_vs_halo/<Model>/` | Each model's redesign vs. the halophilic homolog |
| `data/ecoli/<Model>/` | Redesign vs. native for the 4,229-protein *E. coli* set |
| `redesign/` | FASTAs, alignments and substitution matrices behind Figure 3B–D (`bin/run_spast*.py`, `bin/spast_figures.py`) |
| `pdb/` | Structures and surface-charge renders for Figure 2D–E |
| `stats/` | Sign-test tables; `sign_tests_table.tex` is `\input` by the paper as Table S2 |
| `HaloMPNN_trained_model/` | Model weights, training log, data splits, and the Figure S3 curves |

### Rebuilding from scratch

```bash
bash data/setup_paul2008.sh     # cluster only: stage raw metric CSVs
bash data/setup_redesign.sh     # cluster only
bash data/setup_ecoli.sh        # cluster only
bash data/prepare_data.sh       # filter every set to the shared 1,433 pairs
bash fig2/make_fig2.sh
bash fig3/make_fig3.sh
bash figS2/make_figS2.sh
bash figS3/make_figS3.sh
```

Every `make_*.sh` resolves the repo root from its own location and `cd`s there,
so they can be run from anywhere. `data/limits.sh` holds the shared axis ranges
that keep all the joint grids on identical x/y limits.

## Additional figures (not in main.pdf)

| Folder | Contents |
|--------|----------|
| `additional_figures/redesign_grids/` | Redesign hist/joint and scatter grids for all four models, vs. non-halophilic and vs. halophilic natives, plus the halophile-overlay variant |
| `additional_figures/paul2008_all_pairs/` | Figure 2A/B drawn on the full (unfiltered) homolog set, with surface hydrophobicity in place of the core metric |
| `additional_figures/ecoli_redesign/` | *E. coli* comparisons beyond the two Figure S2 panels |
| `additional_figures/ecoli_composite/` | Assembled *E. coli* figure (boxplots + substitution tables); only its boxplot row is used, as Figure S2 |
| `additional_figures/delta_boxplots/` | Full delta-boxplot grid and the standalone core boxplot |
| `additional_figures/elo_rankings/` | ELO ranking plot |
| `additional_figures/training_set_pI/` | Predicted-pI histogram for the training set (cluster only) |
| `additional_figures/poster/` | RosettaCon 2026 poster and its combined-row figure |
| `additional_figures/superseded/` | Older renders kept for reference |

## Plotting code

`bin/` holds the shared Python plotting modules. Paths in them are relative to
the repo root, so run them from there (the `make_*.sh` scripts already do).
Activate the environment first — on the cluster
`conda activate /projects/f_sdk94_1/conda/envs/biopython`, locally `conda
activate bioc`.

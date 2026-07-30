# HaloMPNN figures

Figure sources for the HaloMPNN preprint. 

## Trained model
Trained model weights can be found at `HaloMPNN_trained_model/model_weights/epoch_last.pt`. 

## Source data

| Folder | Contents |
|--------|----------|
| `data/paul2008_homologs_filtered/` | Halophile/non-halophile homolog pairs (1,433) |
| `data/redesign_vs_nonhalo/<Model>/` | Each model's redesign vs. the non-halophilic native |
| `data/ecoli/<Model>/` | Redesign vs. native for the 4,229-protein *E. coli* set |
| `redesign/` | Native and redesigned sequences (FASTA format), alignments and substitution matrices for Figure 3 |
| `pdb/` | Structures and surface-charge renders for Figure 2D–E |
| `stats/` | Sign-test tables; `sign_tests_table.tex` is Table S2 |
| `HaloMPNN_trained_model/` | Model weights, training log, data splits, and Figure S3 curves |
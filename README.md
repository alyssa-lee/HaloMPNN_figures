# HaloMPNN figures

Figure sources for the HaloMPNN preprint. 

## Trained model
Trained model weights can be found at `HaloMPNN_trained_model/model_weights/epoch_last.pt`. 

## Source data

| Folder | Contents |
|--------|----------|
| `data/paul2008_homologs_filtered/` | Metrics for halophile/non-halophile homolog pairs (1,433) |
| `data/redesign_vs_nonhalo/<MPNN>/` | Metrics for MPNN redesign vs. non-halophilic native (1,433) |
| `data/ecoli/<MPNN>/` | Metrics for MPNN redesign vs. native for the 4,229-protein *E. coli* set |
| `redesign/native/` | Native pre-redesign sequences |
| `redesign/<MPNN>/` | Redesigned sequences from each MPNN model |
| `redesign/acetyl_coA_synthetase/` | Redesigned acetyl-CoA synthetases |
| `redesign/BoPL17/` | Redesigned BoPL17 alginate lyase |
| `redesign/spast_matrices` | Full residue substitution results for homolog set |
| `redesign/ecoli/` | Full residue substitution results for *E. coli* set |
| `pdb/` | Structures and surface-charge renders for Figure 2D–E |
| `stats/` | Sign-test tables; `sign_tests_table.tex` is Table S2 |
| `HaloMPNN_trained_model/` | Model weights, training log, data splits, and Figure S3 curves |
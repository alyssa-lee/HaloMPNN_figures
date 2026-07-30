# BoPL17 native vs. redesign

Layers from PyRosetta `LayerSelector` on `BoPL17_afdb.pdb` (735 res): 245 surface,
490 core+boundary (173 strict core + 317 boundary). Both sequences are 735 aa and
map 1:1 onto the structure, so the same layer assignment is used for both.

Classes: negative = D,E; positive = K,R; large hydrophobic = I,L,M,F.

| Metric | BoPL17 native | BoPL17 redesign |
|---|---|---|
| Negatively charged surface residues (D,E) | 17.96% (44/245) | 39.18% (96/245) |
| Positively charged surface residues (K,R) | 18.78% (46/245) | 10.20% (25/245) |
| Large hydrophobic surface residues (I,L,M,F) | 11.02% (27/245) | 8.16% (20/245) |
| Large hydrophobic core residues (I,L,M,F) | 25.71% (126/490) | 22.45% (110/490) |
| Isoelectric point (pI) | 5.839 | 4.275 |

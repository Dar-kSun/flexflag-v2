Ligand-free mode, built-in detector: the most buried cavity on the AlphaFold DB model (LIGSITE-style grid scan, `flexflag/pockets.py`), then the frozen pocket-pLDDT rule. Same true pockets, labels, splits and bootstrap as R6.

### apobind: 912 proteins (4 failed)

- True pocket recovered (>= 50% of its residues) by a top-3 cavity: 54.8%; by the largest cavity: 35.5%
- Median cavity size: 40 residues (median true pocket: 17)

| Pocket used for the rule | AUROC (> 2 A) | positives |
|---|---|---|
| True pocket (ligand-derived), reference | 0.693 [0.636, 0.749] | 99/912 |
| Best-overlapping top-3 cavity | 0.522 [0.469, 0.581] | 99/912 |
| Largest cavity, no ligand information at all | 0.485 [0.423, 0.548] | 99/912 |

### external: 833 proteins (0 failed)

- True pocket recovered (>= 50% of its residues) by a top-3 cavity: 62.5%; by the largest cavity: 45.9%
- Median cavity size: 40 residues (median true pocket: 17)

| Pocket used for the rule | AUROC (> 2 A) | positives |
|---|---|---|
| True pocket (ligand-derived), reference | 0.762 [0.710, 0.809] | 84/833 |
| Best-overlapping top-3 cavity | 0.611 [0.552, 0.666] | 84/833 |
| Largest cavity, no ligand information at all | 0.605 [0.551, 0.661] | 84/833 |

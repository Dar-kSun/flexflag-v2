# flexflag

[![CI](https://github.com/Dar-kSun/flexflag-v2/actions/workflows/ci.yml/badge.svg)](https://github.com/Dar-kSun/flexflag-v2/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**Runs after structure retrieval, before docking: before you dock into an AlphaFold
structure, check whether the pocket holds still.**
On 833 protein structures released *after* AlphaFold2's training cutoff, pockets in the
lowest fifth by **pocket pLDDT** reshaped by more than 2 Å between empty and
ligand-bound **14× as often** as pockets in the top fifth (24% vs 1.7%). The rule was
fixed on a separate dataset beforehand. **Whole-protein pLDDT, the usual check, is at
chance** (AUROC 0.44 vs 0.76).

![Risk of pocket change by pocket pLDDT band, discovery and external sets](results/pocket_plddt_bands.png)

> **Status: v0.2.0.** Datasets, labels, cluster-aware evaluation, the pLDDT baseline
> comparison, pre-declared external validation, pre-declared stress tests and the
> `flexflag check`, `flexflag batch` and `flexflag annotate` CLI are done and
> reproducible (`bash scripts/rebuild_all.sh`). See [Status](#status) for what is
> scoped out.

## What this answers, and why

Docking screens molecules against one protein structure, increasingly an AlphaFold
prediction. Proteins flex, and binding pockets can reshape when a ligand binds.
AlphaFold returns one frame, and its confidence score (pLDDT) says how sure it is of
*that* frame, not whether the protein has others. Ensemble methods (MD,
AlphaFold2-RAVE, MSA subsampling) can sample other states but are expensive.
**flexflag is the cheap check in front of them:** is this pocket likely to change shape?
It flags risk. It does not predict the other conformation.

## Quickstart

```bash
pip install git+https://github.com/Dar-kSun/flexflag-v2  # Python ≥ 3.11
flexflag check Q9HWI0 --from-pdb 8evw          # pocket = residues near the ligand in 8EVW
flexflag check P69441 --residues 13,31,35-38   # or give pocket residues (UniProt numbering)
```

```
Q9HWI0  D-alanine--D-alanine ligase A  (346 residues)

Pocket: 30 residues (ATP in 8evw chain A)
Pocket mean pLDDT: 84.5   (whole protein: 89.3)

Pocket-change risk (> 2 Å, empty vs bound): HIGHEST
  band 1 of 5 by pocket pLDDT (< 91.8)
  observed in this band: 21% of 183 APObind pockets,
                         24% of 140 unseen PDB-2019+ pockets
  smoothed estimate: 22%  (base rate about 10%)

Why:
- Pocket pLDDT is in the lowest 40% of pockets studied. Even above 90 ('very
  high' in AlphaFold's usual reading), lower pocket pLDDT marks more change.
- 5 pocket residue(s) have pLDDT < 70.
- When pockets do move, the AlphaFold model resembled the bound (holo) state in
  69% of unseen cases. If you need the empty state, one
  AlphaFold structure is likely the wrong one.
...
```

This example's pocket does move (5.7 Å, 8EVW vs 8EVV). It comes from the evaluation
set, so it illustrates the method rather than being a new prediction. The tool also
misses cases: **adenylate kinase**, the textbook induced-fit enzyme, moves 6 Å but has a
confident pocket (pLDDT 94.7) and scores "moderate". Pocket pLDDT does not see rigid
domains closing over a well-predicted pocket.

`--from-pdb` checks that the PDB entry is actually of the given protein (≥ 90% sequence
match) and refuses otherwise. Without a pocket, `flexflag check <UniProt>` declines to
flag, because whole-protein pLDDT carries no signal (below).

### A whole target list: where to spend ensemble compute

One target is a verdict. A list of targets is a budget decision — which of them deserve
the ensemble sampling nobody can afford to run on all of them. `flexflag batch` ranks
the list, gives **every row a recommended action**, and prices the routing.

```bash
flexflag batch targets.csv -o report.html              # your table: uniprot / pdb / residues
flexflag batch P24941 Q9HWI0 ... -o report.html        # or bare accessions, nothing local
```

```
120 targets · 39 flagged for ensemble sampling (bands 1-2 (highest / elevated)) · 80 to dock as a single frame · 1 could not be flagged

Compute: 39 ensemble runs instead of 120 ensemble runs — 81 ensemble runs less (68%);
estimate, not a measurement: 1 ensemble run per target (the documented default;
--cost-per-ensemble / --cost-unit to change it). The 1 target that could not be
flagged is counted in both figures.
What that buys: on the external set's band rates (n = 833), those 39 targets hold about
8.3 of the 11.7 targets expected to reshape by more than 2 Å (71% of them).
Pockets: 119 of 120 were detected rather than supplied. A different pocket definition
gives a different verdict, so check those rows.
flexflag flags risk. It does not predict the other conformation, and the band cut above
is a budget policy, not part of the validated rule.
```

That run took 120 bare accessions and no local files. Ensembles on the 39 riskiest
rather than all 120 is **a third of the compute, still covering about 71% of the
targets the band rates expect to move** — an expectation over a list with this band
composition, not a probability for any one target. One target had no usable
ligand-bound structure, so it was declined rather than guessed at, and the run says so
instead of quietly scoring it.

The compute figure is **yours**: the default unit is one abstract "ensemble run", and
every cost line says it is an estimate and names the unit cost it used.
`--cost-per-ensemble 120 --cost-unit GPU-hours` prices it in your units. Where to cut
the list (`--ensemble-bands`, default 2) is a budget policy, not part of the rule —
the rule and its band rates do not move.

Given only an accession, flexflag borrows the pocket from the best-resolution
ligand-bound PDB entry of the same protein, which is the definition every number here
was measured with — 119 of the 120 above. If the protein has never been solved with
anything bound, it **declines** rather than guessing: the built-in geometric cavity
scan was measured for this work and is at chance on the discovery set (Section 4), so
it is opt-in only and every row it produces carries that number. A pocket you supply
always wins.

As a pipeline step, it hands your table back with columns added — same rows, same
order, nothing removed — and can stamp the verdict into the receptor files themselves
as `REMARK 999`:

```bash
flexflag annotate targets.csv                     # -> targets.flexflag.csv
flexflag batch receptors/*.cif --stamp-dir prepared/
```

Full worked example over 120 external-set accessions, with no local structure files:
[`results/batch/`](results/batch/) — the
[input list](results/batch/targets.csv), the
[ranked table](results/batch/report.csv) (GitHub renders it), the
[JSON](results/batch/report.json), and `report.html`, which GitHub shows as source, so
download it to read it. Those targets come from the evaluation set, so it illustrates
the output rather than being new predictions. Details and the full column list:
[triage-at-scale](docs/triage-at-scale.md).

## Results

Label: binding-site Cα RMSD between apo and holo after superposing the site; > 2 Å =
"large change" (other thresholds below). Two independent datasets:

| | Source | Proteins | Moving > 2 Å | Evaluation |
|---|---|---|---|---|
| **Discovery** | APObind (PDBbind v2019) | 912 | 99 (10.9%) | 5-fold CV grouped by 30%-identity clusters (669) |
| **External** | PDB-2019+ (built from RCSB + SIFTS) | 833 | 84 (10.1%) | Models frozen on discovery, applied unchanged |

Every holo structure in the external set was released after 2019-01-01, so after
AlphaFold2's training cutoff (2018-04-30) and after PDBbind v2019. All CIs are 95%
cluster bootstraps (clusters resampled, not proteins).

### 1. Whole-protein pLDDT does not predict pocket change

| AUROC, > 2 Å | Discovery (CV) | External (frozen) |
|---|---|---|
| Whole-protein mean pLDDT | 0.528 [0.472, 0.582] | **0.440** [0.377, 0.498] |

A high-confidence AlphaFold model is no less likely to have a pocket that reshapes.
This is the field's default heuristic, and it fails at every threshold tested. v0.1 also
tried richer whole-protein features (PAE inter-domain blocks, sequence composition):
AUROC 0.574 in CV, a gain over pLDDT of +0.046 [−0.027, +0.124] that is **not
significant** at 2 Å, and mostly a protein-family proxy ([findings](docs/findings.md)).

### 2. pLDDT at the pocket does, and the result replicates on unseen structures

| Model (> 2 Å) | Discovery AUROC (CV) | External AUROC (frozen) | External AUPRC |
|---|---|---|---|
| Whole-protein mean pLDDT | 0.528 [0.472, 0.582] | 0.440 [0.377, 0.498] | 0.086 |
| **Pocket mean pLDDT** (one number) | **0.691** [0.633, 0.743] | **0.762** [0.713, 0.810] | 0.237 |
| Pocket model (pocket + whole-protein features, boosting) | 0.746 [0.686, 0.799] | 0.781 [0.721, 0.833] | 0.343 |
| *Confound reference: pocket size alone* | *0.607* | — | — |

- **External gain of pocket pLDDT over whole-protein pLDDT: +0.32 AUROC
  [+0.23, +0.42].**
- **The simple heuristic does most of the work.** The 29-feature pocket model adds
  +0.054 [−0.007, +0.114] in CV and its external CI overlaps the rule's. A protein
  language model adds nothing (Section 4). So the CLI ships the one-number rule.
- **The hardest test:** 485 external proteins with **no** discovery protein in the same
  30% sequence cluster. Pocket pLDDT scores AUROC **0.704** [0.634, 0.773];
  whole-protein pLDDT scores 0.483.
- **Calibration:** the frozen rule's external ECE is 0.047. Band rates are reported
  directly rather than relying on the fitted curve.

Risk by pocket-pLDDT band (edges fixed on the discovery set; the figure above):

| Pocket pLDDT | Discovery: moving > 2 Å | External: moving > 2 Å |
|---|---|---|
| < 91.8 | 21.3% (39/183) | 23.6% (33/140) |
| 91.8–94.6 | 12.6% (23/182) | 18.6% (27/145) |
| 94.6–96.4 | 10.4% (19/182) | 9.0% (15/167) |
| 96.4–97.9 | 7.1% (13/182) | 2.9% (6/209) |
| > 97.9 | 2.7% (5/183) | 1.7% (3/172) |

Nearly all these pockets are "very high confidence" by the usual reading of pLDDT (> 90).
**Within that range, the exact value still matters.**

Threshold sensitivity, external set (frozen):

| Threshold | Positives | Whole-protein pLDDT | Pocket pLDDT |
|---|---|---|---|
| > 1 Å | 202 | 0.569 | 0.732 [0.695, 0.767] |
| > 1.5 Å | 122 | 0.434 | 0.754 [0.714, 0.798] |
| **> 2 Å** | 84 | 0.440 | **0.762** [0.713, 0.810] |
| > 3 Å | 35 | 0.449 | 0.706 [0.611, 0.780] |

### 3. When a pocket moves, AlphaFold usually hands you the bound shape, confidently

For each protein, the AlphaFold DB model's pocket was compared with both crystal
structures (same residues, site-superposed Cα RMSD):

| Moving pockets (> 2 Å) | n | AlphaFold closer to holo | Median AF–holo | Median AF–apo | Pocket pLDDT > 90 |
|---|---|---|---|---|---|
| Discovery | 99 | 80% | 0.60 Å | 2.48 Å | 71% |
| **External** (holo never seen by AlphaFold2) | 84 | **69%** | 0.92 Å | 2.54 Å | 69% |

AlphaFold's preference for the bound-like pocket holds on holo structures it cannot
have memorised. It is weaker there (69% vs 80%), so memorisation may explain part of
the discovery-set figure. It holds whether the apo structure is old (70%, n = 40) or
new (68%, n = 44). In practice: docking hits found in an AlphaFold pocket may look
better than the empty protein supports. If you need the empty or cryptic state, one
AlphaFold model is likely the wrong structure, and AlphaFold's confidence won't warn you.

### 4. Stress tests: trying to break the result

Each check was written down before it was run
([`plan-v0.4`](docs/plan-v0.4-robustness.md), [`plan-v0.5`](docs/plan-v0.5-overnight.md)).
Pocket-pLDDT AUROC at 2 Å, discovery / external:

| Check | Result | Verdict |
|---|---|---|
| Reference (true pocket, 5 Å) | 0.693 / 0.762 | — |
| **Shuffled labels** (200×) | 0.496 / 0.505 | Scoring is not leaking |
| **Same-size decoy patch** elsewhere on the protein (> 15 Å away) | 0.459 / 0.520 | **The signal is pocket-specific** |
| Pocket defined at 4 / 6 / 8 Å | 0.700–0.674 / 0.763–0.743 | Not sensitive to the cutoff |
| Pocket-size tertiles (small / medium / large) | 0.691 / 0.737 / 0.646 (discovery) | Not a pocket-size effect |
| Label: all-heavy-atom RMSD (side chains), matched positive rate | 0.691 / 0.727 | Holds |
| Label: whole-chain superposition | 0.690 / 0.761 | Holds |
| **Label test–retest** (a second, independent apo–holo pair) | κ = 0.20 / 0.44 between pairs; pocket pLDDT predicts the retest label at 0.688 / 0.775, vs 0.654 / 0.836 for the first pair's own RMSD | **Labels are noisy**; the rule tracks the protein about as well as a repeat measurement does |
| **Many ligands per protein** (apo fixed, up to 10 holos) | 88–89% of proteins with ≥ 3 ligands are consistent; "any ligand moves": 0.701 / 0.748 | Pocket change is mostly a property of the protein, not the ligand |
| **No ligand at all:** P2Rank pocket on the AlphaFold model (top-1) | 0.577 / 0.670; P2Rank's top pocket is the true one in ~65% | **Works, but weaker.** Best when you know your pocket |
| **No ligand at all, no extra tools:** this repo's own geometric cavity scan (largest cavity) | 0.485 [0.423, 0.548] / 0.605 [0.551, 0.661]; the true pocket is recovered 36% / 46% of the time, and cavities hit the 40-residue cap against a median true pocket of 17 | **It does not work.** At chance on the discovery set, so `flexflag batch` declines rather than using it ([detect.md](results/robustness/detect.md)) |
| **Protein language model:** ESM-2 650M pocket embedding (+ pLDDT) | ESM alone 0.613 / 0.599; ESM + pLDDT vs pLDDT: +0.007 / **−0.065** [−0.131, −0.002] | ESM adds nothing and overfits families; the simple rule wins |
| **Docking** (Vina, crystal ligand re-docked into holo / apo / AlphaFold; external random sample, 145 proteins; [plan](docs/plan-v0.6-docking.md)) | Success 28% / 3% / 10%. Pocket pLDDT vs AlphaFold failure where holo docking worked: **0.593 [0.379, 0.793]** (30/40), same as whole-protein pLDDT (0.587) | **Inconclusive, underpowered.** Does not meet the pre-declared bar; see [findings](docs/findings.md) |

### How these analyses were kept honest

Every analysis after v0.1 was **written down and committed before it was run**:
pocket analysis `f66384c`, external validation `28757f6`, stress tests `6a83c01`,
overnight analyses `23038f4`. The git history shows each plan before its results.

Deviations, all after the plans were written:

- **A bug fix to the label code.** Inspecting the largest label (sirtuin-1, 13.9 Å)
  showed the ligand picker accepting non-standard residues *inside peptide chains*
  (a Fluor-de-Lys substrate peptide; statine in peptidomimetic inhibitors). That
  contradicts the documented definition. 22 discovery and 4 external labels were
  affected. After the fix (regression-tested), every dataset and result was rebuilt.
  Headline numbers barely moved (external 0.763 → 0.762), but the v0.1 whole-protein
  model's 2 Å gain dropped from significant to not significant. This README reports
  the rebuilt numbers.
- An added split of the AlphaFold-state analysis by release date.
- The ESM step was re-run after its first overnight attempt failed on a truncated
  model download.

## How the label is defined

For each apo–holo pair (`flexflag/labels.py`, tested in `tests/test_labels.py`):

1. Take the first model, drop hydrogens and waters, and keep the first altloc.
2. **Ligand:** the non-polymer, non-additive residue (≥ 6 heavy atoms) with the most
   heavy atoms within 5 Å of the protein. Buffers, glycans and ions are excluded.
   Peptide ligands, including modified residues of peptide chains, are out of scope.
3. **Pocket:** residues with any heavy atom within **5 Å** of the ligand.
4. Match apo and holo residues by sequence alignment (handles renumbering and chain
   renaming, which is tested).
5. **Label:** Cα RMSD of the pocket after superposing the pocket itself, so it measures
   deformation rather than whole-protein motion. Large change = > 2 Å.

Checks: adenylate kinase scores 6.1 Å and trypsin + benzamidine 0.16 Å.

**What the pocket features may use:** only the pocket's residue *positions*, as at
docking time. At docking you know where you are docking. In this evaluation those
positions come from the holo ligand. No holo coordinates, ligand identity, ligand size
or pocket size enter any feature. Pocket pLDDT is read from AlphaFold DB.
`tests/test_no_holo_leakage.py` checks that the whole-protein pipeline never reads a PDB
structure.

## Data

- **Discovery: [APObind](https://github.com/devalab/Apobind).** 12,267 pairs →
  quality filters (APObind TM-score ≥ 0.5, identity and coverage ≥ 0.9, crystal apo,
  same UniProt on both sides) → 1,183 proteins → 916 labelled → 912 with the pocket
  mapped onto AlphaFold. One pair per protein, so heavily studied proteins don't
  dominate.
- **External: PDB-2019+** (`scripts/05_external_dataset.py`). Holo: X-ray ≤ 2.5 Å, one
  protein entity, a ligand of ≥ 150 Da, released ≥ 2019-01-01 (40,469 entries that map
  to one UniProt in SIFTS). Apo: X-ray ≤ 2.5 Å, one protein entity, no non-polymer
  entities at all (16,821). Pairs need the same single UniProt and ≥ 90% overlapping
  UniProt ranges → 971 proteins → 833 labelled.
- Every dropped pair and protein is listed with its reason: `results/dropped.csv`,
  `results/external/dropped.csv`.
- Structures come from RCSB, UniProt mapping from SIFTS, and predictions and confidence
  from AlphaFold DB (v6 files).

## Reproduce

```bash
python -m venv .venv && .venv/bin/pip install -e ".[dev]"   # Windows: .venv\Scripts\
pytest                                   # 94 tests, offline, a few seconds
bash scripts/rebuild_all.sh              # every dataset and result, ~1 h with a warm cache
```

Individual steps, in order:

| Script | What it does |
|---|---|
| `00_feasibility.py` | 10 APObind pairs end to end, with timings |
| `01_build_dataset.py` | Discovery set (~15 min cold, ~1.3 GB cache in `data/cache/`) |
| `02_train_eval.py` | v0.1 whole-protein comparison (needs MMseqs2) |
| `03_pocket.py`, `04_pocket_model.py` | AlphaFold vs apo/holo at the pocket; pocket-level CV |
| `05_external_dataset.py`, `06_external_eval.py` | External PDB-2019+ set; frozen rule, band figure |
| `07_export_rule.py` | Writes `flexflag/rule.json` for the CLI |
| `08_robustness.py`, `09_retest.py` | Stress tests R1–R4; label test–retest |
| `10_p2rank.py` | Ligand-free mode (needs Java 17+ and P2Rank 2.5) |
| `11_esm_embed.py`, `12_esm_eval.py` | ESM-2 embeddings (GPU recommended; `pip install torch fair-esm`) and evaluation |
| `13_multipair.py` | Many ligands per protein |
| `14_docking.py` | Docking validation with AutoDock Vina 1.2.7 (`pip install -e ".[docking]"` plus the Vina executable; `--hours` sets a time budget) |
| `15_detect.py` | The built-in geometric pocket detector, measured on the same harness as `10_p2rank.py` (no extra tools) |

`data/apobind_pairs.csv` (the APObind pair list) is committed. Regenerating it from
APObind's `apobind_all.csv` needs one manual browser download (see
[data-choice](docs/data-choice.md)). Results are deterministic given the dataset
(seed 0), and the committed `results/` match the numbers above.

**How closely a rebuild matches, and why not exactly.** Both datasets are assembled
from live databases, so the protein list moves as the PDB grows and entries are
remediated. A rebuild on 2026-12-01 found 907 discovery pairs against the committed 916
and 842 external against 833, and refitted the rule to
`sigmoid(6.807 − 0.0954 · pocket pLDDT)` against the published
`sigmoid(6.821 − 0.0957 · pocket pLDDT)` — the same rule to three decimal places, on a
set that is 1% different. Expect that, not a bit-identical result. `flexflag/rule.json`
and `results/` stay as published, and `tests/test_rule_frozen.py` fails if anything
moves them, so a rebuild cannot quietly reissue the numbers the README quotes.

Two things that made rebuilds untrustworthy, both now fixed and tested:

- A **rate-limited run used to look successful.** Failed downloads were recorded in
  `dropped.csv` beside the scientific exclusions, so a run at the old `--workers 24`
  silently kept 563 of 916 pairs and refitted the rule to
  `sigmoid(4.341 − 0.0698 · pocket pLDDT)` without raising. Both builds now refuse to
  write a dataset that lost proteins to the network; `--allow-network-drops` overrides
  it deliberately. Download concurrency defaults to 6 (`FLEXFLAG_WORKERS`).
- **Caches derived from the dataset went stale.** The cached clustering was reused if
  it merely existed, so a grown external set ended the run in a `KeyError` an hour in.
  Coverage now decides, and `rebuild_all.sh` clears those caches first.

**Tools on Windows.** MMseqs2: unzip the `mmseqs-win64` release to a path without
spaces (default looked up: `%LOCALAPPDATA%\flexflag\mmseqs`), then run
`mmseqs\bin\busybox.exe --install <that bin folder>` once (hard links, no admin), or set
`FLEXFLAG_MMSEQS`. P2Rank: unpack P2Rank 2.5.1 and a Java 17+ runtime under
`%LOCALAPPDATA%\flexflag\`, or set `FLEXFLAG_P2RANK` / `FLEXFLAG_JAVA`. Long unattended
runs: `powershell -ExecutionPolicy Bypass -File scripts\overnight.ps1`.

## Limitations

- **Moderate discrimination.** AUROC 0.76 means a useful prior, not a verdict. Even in
  the riskiest band, three in four pockets do *not* move more than 2 Å.
- **Noisy ground truth.** Two independent apo–holo pairs of the same protein agree only
  moderately on the 2 Å label (κ = 0.20–0.44). Part of the remaining error is in the
  labels, and part is real ligand-to-ligand variation.
- **Misses confident domain closures.** Adenylate kinase is the example. Hinge motions
  that close rigid, well-predicted domains over a pocket are invisible to pLDDT.
- **The pocket must be supplied, or borrowed from a ligand-bound structure.** Pocket
  prediction without a ligand loses most of the signal: P2Rank's top-1 pocket gives
  0.58–0.67, and this repo's own geometric cavity scan is at chance on the discovery
  set (Section 4). `flexflag batch` over a bare accession therefore borrows the pocket
  from a ligand-bound PDB entry of the same protein and declines when there is none,
  rather than guessing. A pocket that only forms on binding (cryptic) may be hard to
  specify at all.
- **Datasets.** Both lean toward well-studied, crystallisable drug targets (30–39%
  human). Viral polyproteins (no AlphaFold DB model), proteins over 1,500 residues and
  peptide ligands are excluded. The external set's "strict apo" rule (no ligands, ions
  or buffers at all) is conservative, and its holo ligands include cofactors.
- **The label is backbone-only (Cα).** It holds with an all-heavy-atom label, but
  side-chain rotamer changes inside a fixed backbone are not targeted.
- **Crystal artefacts.** Crystal packing, different constructs and resolution
  differences can create or hide apparent motion.
- **Clustering at 30% identity** is the standard but does not remove all remote
  homology.
- **Not yet shown to predict docking failure.** In a time-boxed docking check (145
  external proteins, only 40 where holo re-docking worked), pocket pLDDT did not
  reliably predict which AlphaFold-model dockings fail. The test was too small to
  settle it either way.
- This repo flags risk. **The tool does not predict conformations, run docking, or
  make any claim about drug efficacy or clinical outcomes.** (Docking was used once,
  as a validation experiment.)

## Status

**v0.2.0.** Done: both datasets, labels, cluster-aware CV with a leakage assertion,
pLDDT baselines, pocket-level analysis, pre-declared external validation, calibration,
threshold sensitivity, the stress tests in Section 4, and the CLI — `flexflag check`
for one target, `flexflag batch` for a whole list, `flexflag annotate` as a pipeline
step ([spec](docs/SPEC_TRIAGE_AT_SCALE.md),
[decisions](docs/triage-at-scale.md)).

Scoped out of the triage work, deliberately: no compute-cost default is shipped (the
unit cost is yours, and every cost line says so); nothing was retuned; no new file
format was invented; and the other pre-wet-lab handoff checks are not built — only the
output shape that admits them.

Next:

- **A full-size docking test.** The time-boxed run (2.5 h, 145 proteins) was
  inconclusive. The full external set (`scripts/overnight_docking.ps1`, about 10 h)
  would roughly quadruple the primary-endpoint sample.
- Features aimed at hinge closures (the adenylate kinase failure mode).
- **Better ligand-free pocket selection.** This is now the clearest gap: both options
  measured (P2Rank top-1, and the built-in cavity scan) lose most of the signal, so a
  protein never solved with a ligand cannot be flagged at all.
- Side-chain-specific labels.
- Further pre-flight checks under the same verdict table.

## Citations

- Jumper et al. (2021). Highly accurate protein structure prediction with AlphaFold.
  *Nature* 596, 583–589.
- Varadi et al. (2024). AlphaFold Protein Structure Database in 2024. *Nucleic Acids
  Research* 52, D368–D375.
- Aggarwal, Gupta & Priyakumar (2021). APObind: a dataset of ligand unbound protein
  conformations for machine learning applications in de novo drug design. ICML 2021
  Workshop on Computational Biology; arXiv:2108.09926.
- Liu et al. (2017). Forging the basis for developing protein–ligand interaction
  scoring functions (PDBbind). *Accounts of Chemical Research* 50, 302–309.
- Dana et al. (2019). SIFTS: updated Structure Integration with Function, Taxonomy and
  Sequences resource. *Nucleic Acids Research* 47, D482–D489.
- Burley et al. (2023). RCSB Protein Data Bank (RCSB.org). *Nucleic Acids Research* 51,
  D488–D508.
- Steinegger & Söding (2017). MMseqs2 enables sensitive protein sequence searching for
  the analysis of massive data sets. *Nature Biotechnology* 35, 1026–1028.
- Krivák & Hoksza (2018). P2Rank: machine learning based tool for rapid and accurate
  prediction of ligand binding sites from protein structure. *Journal of
  Cheminformatics* 10, 39.
- Lin et al. (2023). Evolutionary-scale prediction of atomic-level protein structure
  with a language model (ESM-2). *Science* 379, 1123–1130.
- Vani, Aranganathan, Wang & Tiwary (2023). AlphaFold2-RAVE: from sequence to Boltzmann
  ranking. *Journal of Chemical Theory and Computation* 19, 4351–4354.
- del Alamo, Sala, Mchaourab & Meiler (2022). Sampling alternative conformational
  states of transporters and receptors with AlphaFold2. *eLife* 11, e75751.
- Buttenschoen, Morris & Deane (2024). PoseBusters: AI-based docking methods fail to
  generate physically valid poses or generalise to novel sequences. *Chemical Science*
  15, 3130–3139.

MIT licence. Built by Aryan Sinha (IIT Kharagpur).

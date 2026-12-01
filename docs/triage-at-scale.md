# Triage at scale: from a flag to a routing decision

Implements [`SPEC_TRIAGE_AT_SCALE.md`](SPEC_TRIAGE_AT_SCALE.md). This note covers the
decisions that are not obvious from the code: where the tool sits, how the compute
figure is arrived at, what the pocket provenance means, and what was deliberately left
out.

## Where this runs

**After structure retrieval, before docking.** Nothing upstream of structure
retrieval, nothing downstream of docking. `flexflag check` answers for one target;
`flexflag batch` answers for a list and says where to spend ensemble compute;
`flexflag annotate` is the same thing shaped as a preprocessing step.

```
UniProt / target list  ->  structure retrieval  ->  [flexflag]  ->  docking
                                                        |
                                            ranked table + action per target
                                            + what the routing costs
```

## The compute figure is the caller's, not ours

A triage tool is only useful if it can say what the triage is worth. But the price of
an ensemble run depends on the method (MD, AlphaFold2-RAVE, MSA subsampling), the
protein, and whose GPUs they are. flexflag has measured none of that, so it does not
invent a number.

Instead the **unit is one ensemble run**, with a default unit cost of 1. The aggregate
line therefore reads in ensemble runs until you say otherwise:

```
Compute: 24 ensemble runs instead of 120 ensemble runs — 96 ensemble runs less (80%);
estimate, not a measurement: 1 ensemble run per target (the documented default;
--cost-per-ensemble / --cost-unit to change it).
```

Give it your own figure and the same sentence prices the decision:

```bash
flexflag batch targets.csv --cost-per-ensemble 120 --cost-unit GPU-hours
```

```
Compute: 2,880 GPU-hours instead of 14,400 GPU-hours — 11,520 GPU-hours less (80%);
estimate, not a measurement: 120 GPU-hours per target (your figure;
--cost-per-ensemble / --cost-unit to change it).
```

Three rules this line follows everywhere it appears — terminal, HTML panel, JSON
`meta.cost_assumption`:

1. It says **estimate, not a measurement**, every time.
2. It names the unit cost it used and whether that was the default or yours.
3. It does not claim a saving it has not earned. If every target is flagged, it says
   the cut spares nothing. If nothing could be flagged at all, it says so instead of
   reporting a 100% saving.

### What the saving buys, and what it costs you

The compute line is only half the trade. The other half is how much of the risk the
narrowed set still covers, so the line after it sums the external-set band rates:

```
What that buys: on the external set's band rates (n = 833), those 24 targets hold
about 4.9 of the 10.2 targets expected to reshape by more than 2 Å (48% of them).
```

That is an expectation over a list with this band composition, from rates measured on
833 proteins. It is not a probability for any one target, and it does not transfer to
targets unlike those (see [Limits](#limits)).

## The band cut is a policy, not the rule

The rule is frozen: five bands by pocket pLDDT, with observed rates attached
(`flexflag/rule.json`). **Where you cut that list for ensemble sampling is a budget
decision, and it is yours** — `--ensemble-bands N` flags the N riskiest bands, default
2. Nothing is refitted when you change it; the bands and their rates do not move.

The output says this in all four places it could be misread: the terminal summary, the
HTML panel, the JSON metadata (`ensemble_bands_note`), and the `--ensemble-bands` help
text.

| Band | Pocket pLDDT | Moved > 2 Å (external, n = 833) | Default action |
|---|---|---|---|
| 1 highest | < 91.8 | 24% of 140 | sample conformations before docking |
| 2 elevated | 91.8–94.6 | 19% of 145 | sample conformations before docking |
| 3 moderate | 94.6–96.4 | 9.0% of 167 | dock the single frame; ensemble if it is a priority |
| 4 low | 96.4–97.9 | 2.9% of 209 | dock the single frame |
| 5 lowest | > 97.9 | 1.7% of 172 | dock the single frame |

## Pocket provenance travels with every row

**A different pocket definition gives a different verdict.** That is not a caveat, it
is the single largest lever on the answer, so every row says where its pocket came
from, and the summary counts how many were detected rather than supplied.

`--pocket-mode` controls what happens when you give an accession and no pocket:

| Mode | What it does | Validated? |
|---|---|---|
| `auto` (default) | The ligand search, and **declines** if it fails | **Yes**, when it answers |
| `ligand` | Same as `auto`: borrows the pocket from the best-resolution ligand-bound X-ray entry of the same protein (RCSB search by UniProt), then residues within 5 Å of the largest ligand | **Yes** — exactly the definition every published number was measured with |
| `geometric` | Guesses: the most buried cavity on the AlphaFold model, by a LIGSITE-style grid scan. No ligand, no training, no extra tools | **Measured, and it does not work** (0.605 external, 0.485 — chance — discovery). Opt-in only, and every row it makes carries the number |
| `none` | Never detects a pocket | — |

A supplied pocket is always preferred to any of these. If you know your pocket, pass
it — in a `residues` column, or with `flexflag check --residues`.

The ligand search opens up to the 15 best-resolution entries before giving up, because
the RCSB query can only ask for "has a non-polymer" while the label definition is
stricter: peptides, buffers, glycans and ions are not ligands. ABL1 is the worked
example — 71 ligand-bound entries, of which the first eight by resolution are peptide
and myristate complexes and the ninth is a real inhibitor complex.

### The fallback was measured, and then stopped being a fallback

The geometric mode was a code path with no number attached to it, which is the thing
this repo's [CLAUDE.md](../CLAUDE.md) warns against. `scripts/15_detect.py` measures it
on both datasets using the same true pockets, labels, cluster splits and bootstrap as
the P2Rank check (R6), so every ligand-free option reads side by side
([`results/robustness/detect.md`](../results/robustness/detect.md)):

| Pocket fed to the frozen rule | AUROC, discovery (n = 912) | AUROC, external (n = 833) |
|---|---|---|
| Real ligand pocket (reference) | 0.693 [0.636, 0.749] | 0.762 [0.710, 0.809] |
| P2Rank top-1 (R6, needs Java + P2Rank) | 0.577 | 0.670 |
| **Largest geometric cavity (built in)** | **0.485 [0.423, 0.548]** | **0.605 [0.551, 0.661]** |

The reference row reproduces R6's published 0.693 and 0.762 exactly, which is the
check that this harness is measuring the same thing the README reports.

The discovery-set interval spans 0.5, so the built-in scan is **at chance** there. It
recovers the true pocket 36–46% of the time, and its cavities run to the 40-residue cap
where the true pockets have a median of 17 residues.

**So `auto` no longer falls back to it.** Handing someone a confident-looking band
built on a chance-level pocket is worse than saying nothing, so the default declines
and the message names the opt-in and what it would cost:

```
could not flag: no usable ligand pocket in the 15 best-resolution of 71 ligand-bound
entries of P00519 (...). Supply the pocket residues, or a structure with a ligand in
it. --pocket-mode geometric will guess at the pocket, but it is measured at AUROC
0.605 against 0.762 for a real ligand pocket, so the verdict would not mean much
```

This matters rarely: on the 120-target example, 119 of 120 got the validated
ligand-derived definition and exactly one was declined.

## Pipeline integration: no new file format

flexflag reads the target list you already have and hands back a file your pipeline
already accepts. There is no flexflag format.

**A target table in, the same table out, columns appended:**

```bash
flexflag annotate targets.csv                 # -> targets.flexflag.csv
```

Nothing is removed, extra columns are carried through, and **rows come back in your
order** — a pipeline may line this file up against another one — with the ranking kept
as `flexflag_rank`. Added columns: `flexflag_rank`, `flexflag_verdict`,
`flexflag_band`, `flexflag_action`, `flexflag_pocket_plddt`, `flexflag_pocket_source`,
`flexflag_band_rate_external`, `flexflag_note`.

Recognised column names (first match wins, case-insensitive):

| Meaning | Accepted names |
|---|---|
| Accession | `uniprot`, `uniprot_id`, `uniprot_ac`, `accession`, `acc` |
| Structure | `structure`, `receptor`, `model`, `pdb`, `pdb_id`, `file`, `path`, `holo` |
| Pocket | `residues`, `pocket`, `pocket_residues`, `site`, `site_residues` |
| Label | `name`, `target`, `target_name`, `label`, `gene` |

**The verdict stamped into the receptor file itself:**

```bash
flexflag batch receptors/*.cif --stamp-dir prepared/
```

Each receptor is copied with `REMARK 999` records carrying the verdict, the band, the
observed rate, the pocket and its provenance, the recommended action, and the line
`RISK FLAG ONLY: NOT A PREDICTION OF THE OTHER CONFORMATION`. `REMARK` is part of the
PDB format, so every docking tool already reads past it, and the records are plain
ASCII. A PDB input is copied with the coordinate lines byte-for-byte unchanged; an
mmCIF input is converted by gemmi.

**Other shapes that work without conversion:**

```bash
flexflag batch targets.tsv                    # TSV, same columns
flexflag batch accessions.txt                 # one accession or path per line, # comments
flexflag batch targets.json                   # list of objects, or just a list of strings
flexflag batch P24941 Q9HWI0 model.cif        # straight on the command line
flexflag batch targets.csv --json out.json    # machine-readable, assumptions included
```

A local predicted model needs no accession: pLDDT is read from the B-factor column, as
AlphaFold and ColabFold write it. A file whose B-factors cannot be pLDDT is refused by
name rather than silently scored, so a crystal structure cannot slip through.

## Towards a pre-flight suite

"Does the pocket hold still" is one question on the list you would want answered before
a docking campaign. Others — is the construct right, are the termini and loops real, is
the protonation sensible, is the pocket occupied by something in the model — are out of
scope here, and guessing at them would be worse than leaving them out.

What is built is the **shape** that admits them. A target holds a list of checks, each
with its own verdict, action, evidence and band; the table row-spans the target and
pocket cells across its checks. A second check becomes extra rows under the same
verdict column, and `CHECK_NAME` in `flexflag/batch.py` is the only place the current
single check is named. Nothing about the output needs redesigning to add one.

## Limits

Printed on every run and in every report, not buried here:

1. **flexflag flags risk.** It does not predict the other conformation, does not run
   docking, and makes no claim about any compound.
2. **The bands are empirical**, from 912 APObind pockets (discovery) and 833 PDB-2019+
   pockets released after AlphaFold2's training cutoff (external). The set size is
   stated with every rate. They are not probabilities for a target unlike those.
3. **Discrimination is moderate**: AUROC 0.76 [0.71, 0.81] on the external set. Even in
   the riskiest band, about three in four pockets do not move more than 2 Å.
4. **The pocket definition drives the answer.** Rows marked *detected* had none
   supplied.
5. **Known blind spot**: a rigid, well-predicted domain closing over a pocket.
   Adenylate kinase moves 6 Å and scores "moderate".
6. **The rule is frozen** and was not retuned for any of this.

## Scoped out, deliberately

- **No new cost model.** No GPU-hour or currency default is shipped. See above.
- **No retuning.** Not the coefficients, not the band edges, not the rates. Pinned by
  `tests/test_rule_frozen.py`.
- **No other pre-flight checks** — only the shape that admits them.
- **No hosted service.** "Hosted convenience path" in the spec means zero local setup:
  a bare accession is enough, because the structure, the pLDDT and a pocket can all be
  fetched. It does not mean a server, and none is run.
- **No conformation prediction, ever.** That is the one claim this tool must not make.

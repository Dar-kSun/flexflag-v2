# SPEC — triage at scale: from a flag to a routing decision

Status: implemented in v0.2.0 (`flexflag batch`, `flexflag annotate`). See [triage-at-scale.md](triage-at-scale.md) for the decisions this spec left open and what was scoped out. This document is kept as written, as the pre-declared spec.

## 0. Context for the implementing agent

Read `CLAUDE.md` and the README first. The rule, the pre-declared external validation and the ten stress tests are fixed and are not to be revisited by this work.

This repo is further along than the others in this family: it installs, it runs on an accession, and it returns a decision rather than a diagnosis. The work here is to make it survive inside somebody else's pipeline.

## 1. Evidence that this is wanted

- A 2026 taxonomy of pre-wet-lab computational work names the recurring failure at the computational-to-experimental handoff as "consistency between the model and the biological material: protonation states, retained waters, MSA depth, codon usage, and assembly-junction fidelity, tracked from computational design through experimental handoff." (https://arxiv.org/pdf/2606.05405)
- That is a published list of named pre-flight failure modes. **This repo covers exactly one of them: whether the pocket holds still.** A pre-flight suite over the whole list is a larger product, and this is its first module.
- Docking increasingly runs against predicted rather than experimental structures, which is the condition that makes conformational risk a live cost rather than a theoretical one.

## 2. The user, their day, the friction

**The user.** A computational chemist or structural biologist preparing a virtual screen.

**Their day.** Choose targets, pull structures (increasingly from AlphaFold DB), prepare them, dock a library, rank, hand hits to chemists for synthesis.

**The friction.** Ensemble methods that sample other conformations (MD, AlphaFold2-RAVE, MSA subsampling) are expensive and rationed, so somebody must decide which targets deserve them. Today that decision is intuition, or it is not made at all, and a bad hit rate is never traced back to the structure. Downstream, synthesis spent on hits from a misleading pocket is the real loss.

**The decision this tool should own:** where to spend ensemble compute.

## 3. The artifact

1. **Declared position:** after structure retrieval, before docking. Put that in the first line of the README.
2. **A verdict, not a number.** The CLI already does this with risk bands. Keep it and extend it to a recommended action.
3. **One self-contained file.** A batch run emits a single HTML table a human forwards to whoever holds the compute budget.

## 4. What to build

### 4.1 `flexflag batch`

Input: a list of accessions or structure paths, with pockets given per entry or detected.

Output: one ranked table over all targets, each row carrying the risk band, the observed rate in that band, and **a recommended action**: dock the single frame, or spend ensemble compute here.

Plus the aggregate line, which is the sentence that sells the tool: *of your N targets, k are high risk; running ensembles on those k rather than all N changes the compute bill from X to Y.*

### 4.2 The cost model

To produce that line the tool needs a crude cost per ensemble run. Do not invent one. Take it as a user-supplied parameter with a documented default, state the assumption in the output, and let the user override it. A clearly-labelled assumption is acceptable; a hidden one is not.

### 4.3 Pipeline integration

The highest-value work in this document. A one-line preprocessing step that annotates structures before docking, in whatever form the common pipelines accept. One-line additions survive reorganisations; separate tools get dropped.

Accept and emit the formats those pipelines already use. Do not require a new file format for anything.

### 4.4 Hosted convenience path

Given a UniProt accession and nothing else: fetch from AlphaFold DB, detect candidate pockets, return the table. Zero setup is what converts a reader into a user.

### 4.5 The pre-flight suite, as a direction not a task

The cited handoff list has several named failure modes and this repo covers one. Do not build the others speculatively. Do structure the output so that additional checks can be added as rows under a common verdict, so the repo can become the pre-flight suite if the first module earns it.

## 5. Honesty constraints

1. **It flags risk. It does not predict the other conformation.** The README says this; the batch output must too, on every run.
2. **Bands are empirical, not causal.** The observed rate in a band is what was measured on the discovery and external sets, with their sizes stated. Do not present a band as a probability for a target unlike those.
3. **The rule is frozen.** No retuning on new data without a new pre-declaration, and any retune is a new version with its own validation.
4. **The cost line is an estimate built on a user-supplied unit cost.** Label it as such every time it is printed.
5. **Pocket definition drives the answer.** When the pocket is detected rather than supplied, say so in the row, because a different pocket definition gives a different verdict.

## 6. Acceptance criteria

- `flexflag batch` runs over at least 100 accessions in one invocation and emits one self-contained HTML file.
- Every row carries a recommended action, not only a band.
- The aggregate cost line states its unit-cost assumption inline.
- The hosted path works from a bare accession with no local structure files.
- Detected-versus-supplied pocket provenance appears per row.
- Existing single-structure behaviour and all published numbers are unchanged, and `bash scripts/rebuild_all.sh` still reproduces them.

## 7. What not to do

- Do not retune the rule.
- Do not ship a default compute cost without labelling it an assumption.
- Do not invent a new file format.
- Do not let the tool imply it predicts the bound conformation.
- Do not add the other handoff checks until this one has an outside user.

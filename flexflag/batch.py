"""`flexflag batch`: one verdict per target over a whole screening list.

Where this sits: after structure retrieval, before docking. One target at a time is
`flexflag check`. A list of targets is a budget decision — which of them deserve the
expensive ensemble sampling (MD, AlphaFold2-RAVE, MSA subsampling) that nobody can
afford to run on everything. So every row carries a recommended action, and the run
ends with what that choice costs.

Three things this file is careful about:

* **The rule is frozen.** Bands and band rates come from `flexflag/rule.json`
  unchanged. Where to cut the list for ensembles is a *budget policy* (`ensemble_bands`),
  not a retuned model, and the output says so.
* **The cost line is an estimate.** The unit cost is the caller's, defaulting to one
  abstract "ensemble run" per target so that nothing is invented. See `Budget`.
* **Pocket provenance travels with the row**, because a different pocket definition
  gives a different verdict.
"""

from __future__ import annotations

import csv
import json
import math
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from flexflag.check import RISK_WORDS, RULE, Report, parse_residues, pocket_from_pdb, score
from flexflag.check import check as check_one
from flexflag.pockets import NoPocket, Pocket, detect, geometric_pocket

CHECK_NAME = "pocket conformational change"

# The band cut is a budget policy, not part of the validated rule: with
# ensemble_bands = 2, the two highest-risk bands are recommended for ensemble sampling.
DEFAULT_ENSEMBLE_BANDS = 2

# Nothing is invented: one ensemble run per target is the unit, so the cost line reads
# in ensemble runs until the caller supplies a price. See `Budget`.
DEFAULT_COST_UNIT = "ensemble runs"

ACTIONS = {
    "ensemble": "sample conformations before docking",
    "single": "dock the single frame",
    "single_watch": "dock the single frame; ensemble only if this target is a priority",
    "none": "cannot flag — supply a pocket",
}

# Column names accepted in an input table, so that an existing target list can be used
# as it stands. The first match wins.
COLUMNS = {
    "uniprot": ("uniprot", "uniprot_id", "uniprot_ac", "accession", "acc"),
    "structure": ("structure", "receptor", "model", "pdb", "pdb_id", "file", "path", "holo"),
    "residues": ("residues", "pocket", "pocket_residues", "site", "site_residues"),
    "name": ("name", "target", "target_name", "label", "gene"),
}

STRUCTURE_SUFFIXES = (".cif", ".mmcif", ".pdb", ".ent", ".cif.gz", ".pdb.gz", ".ent.gz")

# Refusing to read a crystal structure's B-factors as pLDDT. Measured on the committed
# fixtures: predicted models are 100% flat within a residue, crystal structures 0-17%.
MIN_MODEL_PLDDT = 20.0
MIN_FLAT_FRACTION = 0.9


@dataclass
class Target:
    """One line of the caller's list."""

    key: str  # how the row is identified in the output
    uniprot: str | None = None
    structure: str | None = None  # PDB ID or local file: supplies the pocket, maybe the pLDDT
    residues: list[int] | None = None  # pocket, in UniProt (or model) numbering
    name: str | None = None
    extra: dict[str, str] = field(default_factory=dict)  # original columns, for `annotate`
    order: int = 0  # position in the caller's list, so `annotate` can hand it back in order


@dataclass
class Check:
    """One pre-flight check on one target.

    flexflag answers one of the questions on the pre-wet-lab handoff list (does the
    pocket hold still). Rows are grouped per target so further checks can be added
    under the same verdict column without redesigning the output.
    """

    name: str
    verdict: str  # "HIGHEST" ... "LOWEST", or "not checked"
    action: str
    detail: str
    evidence: str = ""
    band: int | None = None  # 0 = riskiest, for colouring; None = not checked
    flagged: bool = False  # True = recommended for ensemble sampling


@dataclass
class Row:
    target: Target
    report: Report | None = None
    pocket: Pocket | None = None
    residues_shown: list[int] = field(default_factory=list)
    checks: list[Check] = field(default_factory=list)
    error: str | None = None

    @property
    def band(self) -> int | None:
        return self.report.band if self.report else None

    @property
    def flagged(self) -> bool:
        return any(c.flagged for c in self.checks)

    @property
    def sort_key(self) -> tuple:
        """Riskiest first; unflaggable targets last."""
        if self.report is None or self.report.pocket_plddt is None:
            return (2, 0.0, self.target.key)
        return (0, self.report.pocket_plddt, self.target.key)


# --------------------------------------------------------------------------- input


def _looks_like_structure(token: str) -> bool:
    low = token.lower()
    return low.endswith(STRUCTURE_SUFFIXES) or Path(token).exists()


def _column(header: list[str], kind: str) -> str | None:
    lowered = {h.strip().lower(): h for h in header}
    for candidate in COLUMNS[kind]:
        if candidate in lowered:
            return lowered[candidate]
    return None


def target_from_token(token: str) -> Target:
    token = token.strip()
    if _looks_like_structure(token):
        return Target(key=Path(token).name, structure=token)
    return Target(key=token.upper(), uniprot=token.upper())


def _target_from_row(row: dict[str, str], header: list[str]) -> Target:
    def get(kind: str) -> str:
        column = _column(header, kind)
        return (row.get(column) or "").strip() if column else ""

    uniprot, structure = get("uniprot"), get("structure")
    residues, name = get("residues"), get("name")
    if not (uniprot or structure):
        raise ValueError(
            "no target column found; expected one of "
            f"{', '.join(COLUMNS['uniprot'] + COLUMNS['structure'])}"
        )
    return Target(
        key=name or uniprot.upper() or Path(structure).name,
        uniprot=uniprot.upper() or None,
        structure=structure or None,
        residues=parse_residues(residues) if residues else None,
        name=name or None,
        extra=dict(row),
    )


def number_targets(targets: list[Target]) -> list[Target]:
    """Record each target's place in the caller's list, so `annotate` can restore it."""
    for i, target in enumerate(targets):
        target.order = i
    return targets


def read_targets(path: str | Path) -> tuple[list[Target], str | None, list[str]]:
    """Read a target list. Returns (targets, delimiter or None for a plain list, header).

    Accepted as they are, with no new format: a CSV or TSV target table (any extra
    columns are carried through), a JSON list of objects or accessions, or a plain
    text file with one accession or structure path per line.
    """
    targets, delimiter, header = _read_list(path)
    return number_targets(targets), delimiter, header


def _read_list(path: str | Path) -> tuple[list[Target], str | None, list[str]]:
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig")
    if path.suffix.lower() == ".json":
        data = json.loads(text)
        targets = []
        for item in data:
            if isinstance(item, str):
                targets.append(target_from_token(item))
            else:
                keys = list(item)
                targets.append(_target_from_row({k: str(v) for k, v in item.items()}, keys))
        return targets, None, []
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        raise ValueError(f"{path.name} has no targets in it")
    delimiter = "\t" if "\t" in lines[0] else ","
    header = next(csv.reader([lines[0]], delimiter=delimiter))
    if any(_column(header, kind) for kind in COLUMNS):
        rows = list(csv.DictReader(lines, delimiter=delimiter))
        return [_target_from_row(r, header) for r in rows], delimiter, header
    if len(header) > 1:
        raise ValueError(
            f"{path.name}: no column named "
            f"{' / '.join(COLUMNS['uniprot'][:3])} or {' / '.join(COLUMNS['structure'][:3])}"
        )
    return [target_from_token(ln) for ln in lines], None, []


# ------------------------------------------------------------------- local models


def plddt_from_structure(path: str | Path) -> tuple[np.ndarray, list[int], str]:
    """Per-residue pLDDT from the B-factor column, as AlphaFold and ColabFold write it.

    Returns (pLDDT, the residue numbers it belongs to, a description). Raises ValueError
    if the B-factors cannot be pLDDT, so a crystal structure is not scored by mistake.
    """
    from flexflag.labels import protein_residues, read_model

    residues = protein_residues(read_model(path)[0])
    if not residues:
        raise ValueError(f"{Path(path).name}: no amino-acid residues with a C-alpha atom")
    values = np.array([float(np.mean([a.b_iso for a in r])) for r in residues])
    numbers = [r.seqid.num for r in residues]
    name = Path(path).name
    if values.max() > 100.0 or values.min() < 0.0 or values.mean() < MIN_MODEL_PLDDT:
        raise ValueError(
            f"{name}: the B-factor column does not look like pLDDT "
            f"(mean {values.mean():.1f}, range {values.min():.1f}-{values.max():.1f}); "
            "is this a predicted model?"
        )
    # pLDDT is a per-residue score, so AlphaFold and ColabFold write the same value on
    # every atom of a residue. A crystal structure's B-factors vary within a residue,
    # which catches the case where the range alone happens to look like pLDDT.
    flat = sum(max(a.b_iso for a in r) - min(a.b_iso for a in r) < 1e-6 for r in residues)
    if flat / len(residues) < MIN_FLAT_FRACTION:
        raise ValueError(
            f"{name}: the B-factor column varies within residues "
            f"({flat / len(residues):.0%} of residues have one value, expected "
            f"{MIN_FLAT_FRACTION:.0%}+), so it is a crystallographic B-factor rather "
            "than pLDDT; pass the UniProt accession instead"
        )
    return values, numbers, f"local model {name}"


# ---------------------------------------------------------------------- scoring


def _pocket_for(target: Target, pocket_mode: str) -> Pocket:
    """Resolve the pocket: supplied, from a given structure, or detected."""
    if target.residues:
        return Pocket(target.residues, "supplied", detected=False)
    if target.structure:
        if target.uniprot:
            residues, source = pocket_from_pdb(target.uniprot, target.structure)
            return Pocket(residues, f"supplied structure: {source}", detected=False)
        # A local model with no accession: its own ligand if it has one, else geometry.
        try:
            residues, source = _pocket_from_file_ligand(target.structure)
            return Pocket(residues, f"supplied structure: {source}", detected=False)
        except (ValueError, LookupError):
            residues = geometric_pocket(target.structure)
            return Pocket(
                residues,
                f"detected: largest buried cavity in {Path(target.structure).name}, "
                f"{len(residues)} residues (geometric, unvalidated)",
                detected=True,
            )
    if not target.uniprot:
        raise NoPocket("no accession and no structure")
    return detect(target.uniprot, pocket_mode)


def _pocket_from_file_ligand(path: str | Path) -> tuple[list[int], str]:
    """Residues within 5 A of the largest ligand in a structure file, own numbering."""
    from flexflag.config import SITE_CUTOFF_A
    from flexflag.labels import (
        LabelError,
        find_ligand,
        protein_residues,
        read_model,
        site_residues,
    )

    model = read_model(path)
    chains = [ch.name for ch in model if protein_residues(ch)]
    try:
        ligand, _, chain = find_ligand(model, chains)
    except LabelError as e:
        raise ValueError(str(e)) from None
    residues = protein_residues(model.find_chain(chain))
    site = site_residues(residues, ligand, SITE_CUTOFF_A)
    if len(site) < 3:
        raise ValueError("fewer than 3 residues around the ligand")
    numbers = sorted(residues[i].seqid.num for i in site)
    return numbers, f"{ligand.name} in {Path(path).name} chain {chain}"


def _check_for(report: Report, pocket: Pocket, ensemble_bands: int) -> Check:
    band = report.band
    external = RULE["bands"]["external"][band]
    discovery = RULE["bands"]["apobind"][band]
    flagged = band < ensemble_bands
    if flagged:
        action = ACTIONS["ensemble"]
    elif band == ensemble_bands:
        action = ACTIONS["single_watch"]
    else:
        action = ACTIONS["single"]
    return Check(
        name=CHECK_NAME,
        verdict=RISK_WORDS[band].upper(),
        action=action,
        detail=(
            f"pocket pLDDT {report.pocket_plddt:.1f}, band {band + 1} of 5 ({external['band']})"
        ),
        evidence=(
            f"{external['frac_gt_2A']:.0%} of {external['n']} unseen PDB-2019+ pockets "
            f"in this band reshaped by more than {RULE['threshold_A']:g} Å "
            f"({discovery['frac_gt_2A']:.0%} of {discovery['n']} in the discovery set)"
        ),
        band=band,
        flagged=flagged,
    )


def assess(
    target: Target,
    pocket_mode: str = "auto",
    ensemble_bands: int = DEFAULT_ENSEMBLE_BANDS,
) -> Row:
    """One target, start to finish. Never raises: failures come back as `Row.error`."""
    row = Row(target=target)
    try:
        pocket = _pocket_for(target, pocket_mode)
        if target.uniprot:
            report = check_one(target.uniprot, pocket.residues, pocket.provenance)
        else:
            # A local predicted model: pLDDT from its B-factor column, own numbering.
            plddt, numbers, description = plddt_from_structure(target.structure)
            index = {n: i + 1 for i, n in enumerate(numbers)}
            positions = [index[n] for n in pocket.residues if n in index]
            if len(positions) < 3:
                missing = [n for n in pocket.residues if n not in index][:5]
                raise ValueError(f"pocket residues not in the model: {missing}")
            report = score(plddt, positions, pocket.provenance, target.key, description)
        row.report, row.pocket, row.residues_shown = report, pocket, pocket.residues
        row.checks = [_check_for(report, pocket, ensemble_bands)]
    except Exception as e:
        # A whole screen must not be lost to one target. Expected failures (no pocket,
        # a bad pocket, nothing in AlphaFold DB) read as themselves; anything else
        # carries its exception type so the row says what actually went wrong.
        expected = isinstance(e, NoPocket | ValueError | LookupError)
        row.error = str(e) if expected else f"{type(e).__name__}: {e}"
        row.checks = [
            Check(
                name=CHECK_NAME,
                verdict="not checked",
                action=ACTIONS["none"],
                detail=str(e),
            )
        ]
    return row


def assess_all(
    targets: list[Target],
    pocket_mode: str = "auto",
    ensemble_bands: int = DEFAULT_ENSEMBLE_BANDS,
    workers: int = 8,
    progress=None,
) -> list[Row]:
    """Assess every target (downloads run in parallel) and return them riskiest first."""

    def one(target: Target) -> Row:
        row = assess(target, pocket_mode, ensemble_bands)
        if progress:
            progress(row)
        return row

    with ThreadPoolExecutor(max(1, workers)) as pool:
        rows = list(pool.map(one, targets))
    return sorted(rows, key=lambda r: r.sort_key)


# ------------------------------------------------------------------- cost model


@dataclass
class Budget:
    """What the triage decision costs, in the caller's own units.

    flexflag has no business inventing the price of an ensemble run: it depends on the
    method, the protein and whose GPUs they are. So the unit is **one ensemble run**
    and the default unit cost is 1.0, which makes the line read in ensemble runs. Pass
    `cost_per_ensemble` and `unit` to price it in GPU-hours, rupees or dollars. Either
    way the printed line says it is an estimate and states the assumption inline.
    """

    n_total: int
    n_flagged: int
    n_unflagged: int
    n_failed: int
    cost_per_ensemble: float = 1.0
    unit: str = DEFAULT_COST_UNIT
    default_cost: bool = True

    @property
    def cost_flagged(self) -> float:
        return self.n_flagged * self.cost_per_ensemble

    @property
    def cost_all(self) -> float:
        return self.n_total * self.cost_per_ensemble

    @property
    def saving(self) -> float:
        return self.cost_all - self.cost_flagged

    @property
    def saving_fraction(self) -> float:
        return self.saving / self.cost_all if self.cost_all else 0.0

    def total(self, cost: float) -> str:
        return f"{_number(cost)} {self.unit}"

    @property
    def assumption(self) -> str:
        """The unit-cost assumption, printed inline wherever a cost appears."""
        unit = self.unit
        if abs(self.cost_per_ensemble - 1) < 1e-9 and unit.endswith("s"):
            unit = unit[:-1]  # "1 ensemble run per target", not "1 ensemble runs"
        source = "the documented default" if self.default_cost else "your figure"
        return (
            f"estimate, not a measurement: {_number(self.cost_per_ensemble)} {unit} "
            f"per target ({source}; --cost-per-ensemble / --cost-unit to change it)"
        )


def _number(x: float) -> str:
    return f"{x:,.0f}" if abs(x - round(x)) < 1e-9 else f"{x:,.2f}"


def budget(
    rows: list[Row], cost_per_ensemble: float = 1.0, unit: str = DEFAULT_COST_UNIT
) -> Budget:
    scored = [r for r in rows if r.report and r.report.band is not None]
    return Budget(
        n_total=len(rows),
        n_flagged=sum(r.flagged for r in rows),
        n_unflagged=len(scored) - sum(r.flagged for r in rows),
        n_failed=len(rows) - len(scored),
        cost_per_ensemble=cost_per_ensemble,
        unit=unit,
        default_cost=cost_per_ensemble == 1.0 and unit == DEFAULT_COST_UNIT,
    )


def expected_movers(rows: list[Row]) -> tuple[float, float]:
    """(expected movers among flagged targets, among all scored targets).

    Sums the external-set rate of each target's band. This is what the band rates
    measured on PDB-2019+ imply for a list with this band composition -- not a
    probability for any one target, and not a claim about targets unlike those.
    """
    rates = [RULE["bands"]["external"][r.band]["frac_gt_2A"] for r in rows if r.band is not None]
    flagged = [
        RULE["bands"]["external"][r.band]["frac_gt_2A"]
        for r in rows
        if r.band is not None and r.flagged
    ]
    return math.fsum(flagged), math.fsum(rates)


def _compute_line(bud: Budget) -> str:
    """The cost sentence. It must not claim a saving it has not earned."""
    if bud.n_failed == bud.n_total:
        return (
            "Compute: nothing to say — no target on this list could be flagged, so this "
            "run has not ruled any ensemble out."
        )
    if bud.saving <= 0:
        return (
            f"Compute: {bud.total(bud.cost_all)}, the same as running everything — this "
            f"cut spares nothing on this list; {bud.assumption}."
        )
    unflagged = f"{bud.total(bud.saving)} less ({bud.saving_fraction:.0%})"
    if bud.n_failed == 1:
        note = " The 1 target that could not be flagged is counted in both figures."
    elif bud.n_failed:
        note = f" The {bud.n_failed} targets that could not be flagged are counted in both figures."
    else:
        note = ""
    return (
        f"Compute: {bud.total(bud.cost_flagged)} instead of {bud.total(bud.cost_all)} — "
        f"{unflagged}; {bud.assumption}.{note}"
    )


def summary_lines(rows: list[Row], bud: Budget, ensemble_bands: int) -> list[str]:
    """The aggregate block: the sentence the compute budget holder reads."""
    bands = (
        f"band 1 ({RISK_WORDS[0]})"
        if ensemble_bands == 1
        else f"bands 1-{ensemble_bands} ({' / '.join(RISK_WORDS[:ensemble_bands])})"
    )
    got, total = expected_movers(rows)
    lines = [
        f"{bud.n_total} targets · {bud.n_flagged} flagged for ensemble sampling ({bands})"
        f" · {bud.n_unflagged} to dock as a single frame"
        + (f" · {bud.n_failed} could not be flagged" if bud.n_failed else ""),
        "",
        _compute_line(bud),
    ]
    if total > 0:
        lines.append(
            f"What that buys: on the external set's band rates (n = {RULE['n_external']}), "
            f"those {bud.n_flagged} targets hold about {got:.1f} of the {total:.1f} "
            f"targets expected to reshape by more than {RULE['threshold_A']:g} Å "
            f"({got / total:.0%} of them)."
        )
    detected = sum(1 for r in rows if r.pocket and r.pocket.detected)
    if detected:
        lines.append(
            f"Pockets: {detected} of {bud.n_total} were detected rather than supplied. "
            "A different pocket definition gives a different verdict, so check those rows."
        )
    lines.append(
        "flexflag flags risk. It does not predict the other conformation, and the band "
        "cut above is a budget policy, not part of the validated rule."
    )
    return lines

"""Finding a pocket when the caller has not supplied one.

`flexflag check` asks for the pocket, because that is what you know at docking time.
A batch run over bare accessions has to find one, and there is no free lunch here:
**a different pocket definition gives a different verdict**, so every pocket found
by this module is labelled in the output as detected rather than supplied.

Two ways, and only the first is a default:

1. **ligand** — borrow the pocket from a real ligand-bound X-ray structure of the same
   protein (RCSB search by UniProt, best resolution first), then use exactly the
   pocket definition the labels use: residues within 5 Å of the largest ligand.
   This is the definition flexflag was validated with. It needs the protein to have
   been solved with something bound, which on a 120-target sample was true for 119.
2. **geometric** — the most buried cavity on the AlphaFold model itself, by a
   LIGSITE-style grid scan (Hendlich, Rippmann & Barnickel, 1997). Self-contained, no
   extra tools, and **it does not work**. Measured on both datasets by
   `scripts/15_detect.py`, on the same true pockets, labels, splits and bootstrap as
   the P2Rank check (results/robustness/detect.md): over 912 + 833 proteins, the
   frozen rule on the largest cavity scores AUROC 0.605 [0.551, 0.661] on the external
   set and 0.485 [0.423, 0.548] — chance — on the discovery set, against 0.762 and
   0.693 for the real ligand pocket. It finds the true pocket 36-46% of the time, and
   its cavities run to the 40-residue cap where the true pockets have a median of 17.

So `mode="auto"` does the ligand search and then **declines**, rather than dressing a
chance-level pocket as a risk band. `geometric` stays for anyone who asks for it
deliberately, and every row it produces carries that number.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from flexflag.config import (
    DETECT_GRID_A,
    DETECT_MAX_RESIDUES,
    DETECT_PROBE_A,
    DETECT_PSP_MIN,
    SITE_CUTOFF_A,
)
from flexflag.data import alphafold
from flexflag.labels import protein_residues, read_model

POCKET_MODES = ("auto", "ligand", "geometric", "none")

# The measurement that decides the above, from results/robustness/detect.md: the frozen
# rule over the largest geometric cavity, against the same rule over the real ligand
# pocket, on the external set. Rebuild with `python scripts/15_detect.py`.
GEOMETRIC_AUROC_EXTERNAL = 0.605
GEOMETRIC_AUROC_REFERENCE = 0.762

# The 7 axes scanned for "protein on both sides" (LIGSITE's PSP events).
_AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1))


@dataclass
class Pocket:
    residues: list[int]  # 1-based UniProt positions
    provenance: str  # human-readable, printed in every row
    detected: bool  # False only when the caller supplied the residues


class NoPocket(Exception):
    """No pocket could be found for this target; the message says why."""


def _shift(a: np.ndarray, step: tuple[int, int, int]) -> np.ndarray:
    """`out[x] = a[x + step]`, zero-filled outside the box."""
    out = np.zeros_like(a)
    width = [max(0, n - abs(s)) for n, s in zip(a.shape, step, strict=True)]
    if min(width) == 0:  # shifted clean out of the box
        return out
    src = tuple(slice(max(s, 0), max(s, 0) + w) for s, w in zip(step, width, strict=True))
    dst = tuple(slice(max(-s, 0), max(-s, 0) + w) for s, w in zip(step, width, strict=True))
    out[dst] = a[src]
    return out


def _reach(occupied: np.ndarray, axis: tuple[int, int, int]) -> np.ndarray:
    """True where an occupied cell lies at or beyond this cell along `axis`."""
    reach, step = occupied.copy(), 1
    while step < max(occupied.shape):  # doubling: log2(size) shifts, not size
        reach |= _shift(reach, tuple(c * step for c in axis))
        step *= 2
    return reach


def _cavity_cells(xyz: np.ndarray, spacing: float) -> tuple[np.ndarray, np.ndarray]:
    """Grid cells that sit in a buried cavity. Returns (cell indices, grid origin)."""
    origin = xyz.min(0) - 2 * DETECT_PROBE_A
    shape = np.ceil((xyz.max(0) + 2 * DETECT_PROBE_A - origin) / spacing).astype(int) + 1
    grid = np.stack(np.indices(shape), -1).reshape(-1, 3) * spacing + origin
    occupied = np.zeros(tuple(shape), dtype=bool)
    occupied.reshape(-1)[:] = cKDTree(xyz).query(grid, workers=-1)[0] <= DETECT_PROBE_A
    psp = np.zeros(tuple(shape), dtype=np.int8)
    for axis in _AXES:
        psp += (_reach(occupied, axis) & _reach(occupied, tuple(-c for c in axis))).astype(np.int8)
    return (~occupied) & (psp >= DETECT_PSP_MIN), origin


def geometric_pocket(model_path, rank: int = 0, spacing: float = DETECT_GRID_A) -> list[int]:
    """Residue numbers lining the `rank`-th largest buried cavity of a structure.

    Residue numbers are the structure's own (for an AlphaFold DB model those are
    UniProt positions). Pure geometry: no ligand, no sequence, no training.
    """
    model = read_model(model_path)
    residues = protein_residues(model[0]) if len(model) else []
    if not residues:
        raise NoPocket(f"no amino-acid residues with a C-alpha atom in {Path(model_path).name}")
    atoms = [(a.pos.x, a.pos.y, a.pos.z) for r in residues for a in r]
    xyz = np.asarray(atoms, dtype=float)
    cavity, origin = _cavity_cells(xyz, spacing)
    labels, n = ndimage.label(cavity, structure=np.ones((3, 3, 3), dtype=bool))
    if n == 0:
        raise NoPocket("no buried cavity found on the model")
    sizes = np.bincount(labels.reshape(-1))[1:]
    order = np.argsort(-sizes)
    if rank >= len(order):
        raise NoPocket(f"only {len(order)} cavities found")
    cells = np.argwhere(labels == order[rank] + 1) * spacing + origin
    # Residues lining the cavity, closest first, using the label's own 5 A cutoff.
    tree = cKDTree(cells)
    lining = []
    for res in residues:
        pos = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])
        d = tree.query(pos)[0].min()
        if d <= SITE_CUTOFF_A:
            lining.append((d, res.seqid.num))
    if len(lining) < 3:
        raise NoPocket("the largest cavity has fewer than 3 residues around it")
    lining.sort()
    return sorted(num for _, num in lining[:DETECT_MAX_RESIDUES])


# How many entries the ligand search will open before giving up. The RCSB query asks
# for entries with a non-polymer, but the label definition is stricter -- peptides,
# buffers, glycans and ions are not ligands -- so the best-resolution entries are often
# rejected. ABL1 is the worked example: 71 ligand-bound entries, of which the first
# eight by resolution are peptide and myristate complexes, and the ninth is a real
# inhibitor complex. A limit of 5 silently sent that protein to the geometric
# fallback, which is measured at chance (results/robustness/detect.md).
LIGAND_SEARCH_ENTRIES = 15


def pocket_from_ligand_search(uniprot: str, max_entries: int = LIGAND_SEARCH_ENTRIES) -> Pocket:
    """Borrow the pocket from the best-resolution ligand-bound X-ray entry of this protein."""
    from flexflag.check import pocket_from_pdb  # local: keeps the import graph one-way
    from flexflag.data import rcsb

    entries = rcsb.entries_for_uniprot(uniprot, with_ligand=True)
    if not entries:
        raise NoPocket(f"no ligand-bound X-ray structure of {uniprot} in the PDB")
    reasons = []
    for entry in entries[:max_entries]:
        try:
            residues, source = pocket_from_pdb(uniprot, entry)
        except (ValueError, LookupError) as e:
            reasons.append(f"{entry}: {e}")
            continue
        return Pocket(residues, f"detected: {source}", detected=True)
    tried = min(len(entries), max_entries)
    raise NoPocket(
        f"no usable ligand pocket in the {tried} best-resolution of {len(entries)} "
        f"ligand-bound entries of {uniprot} ({reasons[0]})"
    )


def detect(uniprot: str, mode: str = "auto") -> Pocket:
    """Find a pocket for a bare accession. `mode` is one of POCKET_MODES.

    `auto` means the ligand search and nothing else. It does **not** fall back to the
    geometric scan, because the geometric scan was measured and does not work (see the
    module docstring): handing back a confident-looking band built on a chance-level
    pocket is worse than saying nothing. `geometric` remains available to anyone who
    asks for it on purpose.
    """
    if mode not in POCKET_MODES:
        raise ValueError(f"pocket mode must be one of {', '.join(POCKET_MODES)}")
    if mode == "none":
        raise NoPocket("no pocket supplied (pocket mode 'none')")
    if mode in ("auto", "ligand"):
        try:
            return pocket_from_ligand_search(uniprot)
        except NoPocket as e:
            raise NoPocket(
                f"{e}. Supply the pocket residues, or a structure with a ligand in it. "
                "--pocket-mode geometric will guess at the pocket, but it is measured "
                f"at AUROC {GEOMETRIC_AUROC_EXTERNAL:.3f} against "
                f"{GEOMETRIC_AUROC_REFERENCE:.3f} for a real ligand pocket, so the "
                "verdict would not mean much"
            ) from None
    try:
        model = alphafold.model_path(uniprot)
    except Exception as e:  # no model, or AlphaFold DB unreachable
        raise NoPocket(f"could not fetch the AlphaFold model for {uniprot}: {e}") from None
    residues = geometric_pocket(model)
    return Pocket(
        residues,
        f"detected: largest buried cavity on the AlphaFold model, {len(residues)} residues "
        f"(geometric: AUROC {GEOMETRIC_AUROC_EXTERNAL:.3f} vs "
        f"{GEOMETRIC_AUROC_REFERENCE:.3f} for a real ligand pocket -- treat as a guess)",
        detected=True,
    )

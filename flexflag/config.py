"""Every tunable number in one place, so results can quote them exactly."""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
# Downloads cache: data/cache/ in a repo checkout; ~/.cache/flexflag for an installed
# package (where ROOT is site-packages). FLEXFLAG_CACHE overrides both.
if os.environ.get("FLEXFLAG_CACHE"):
    CACHE_DIR = Path(os.environ["FLEXFLAG_CACHE"])
elif (ROOT / "pyproject.toml").exists():
    CACHE_DIR = DATA_DIR / "cache"
else:
    CACHE_DIR = Path.home() / ".cache" / "flexflag"

# Pair list derived from APObind's apobind_all.csv (see docs/data-choice.md).
PAIRS_CSV = DATA_DIR / "apobind_pairs.csv"

# Binding site = holo-chain residues with any heavy atom within this distance
# of any ligand heavy atom.
SITE_CUTOFF_A = 5.0

# Site RMSD above this counts as "large change". Sensitivity is reported at
# the alternatives too.
LARGE_CHANGE_A = 2.0
LARGE_CHANGE_ALTERNATIVES_A = (1.0, 1.5, 3.0)

# Built-in geometric pocket detection (flexflag/pockets.py), used only when no pocket
# and no ligand-bound structure is available. LIGSITE-style: a grid cell counts as
# protein if it is within DETECT_PROBE_A of a heavy atom, and as cavity if protein lies
# on both sides along at least DETECT_PSP_MIN of 7 axes. Chosen on the two test fixtures
# (adenylate kinase, trypsin); not tuned on either dataset.
DETECT_GRID_A = 1.0
DETECT_PROBE_A = 3.0
DETECT_PSP_MIN = 5
DETECT_MAX_RESIDUES = 40  # median labelled pocket is ~30 residues

# pLDDT below this is "low confidence" (AlphaFold's own convention).
LOW_PLDDT = 70.0

HTTP_TIMEOUT_S = 60

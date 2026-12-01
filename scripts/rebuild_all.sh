#!/usr/bin/env bash
# Rebuild every dataset and result from the download cache, in order.
#   bash scripts/rebuild_all.sh        (from the repo root; ~1 h with a warm cache)
# FLEXFLAG_WORKERS sets the download concurrency (default 6); a cold run takes hours.
# Stops at the first failing step. Log: data/cache/rebuild.log
set -euo pipefail
export PYTHONUTF8=1
PY=.venv/Scripts/python.exe; [ -x "$PY" ] || PY=.venv/bin/python
LOG=data/cache/rebuild.log
: > "$LOG"
run() { echo "=== $* ($(date +%T))" | tee -a "$LOG"; "$PY" -u "$@" >> "$LOG" 2>&1; }

# Download concurrency. AlphaFold DB and RCSB answer HTTP 429 above roughly this, and
# a throttled build used to write a smaller dataset without complaining; the builds now
# refuse instead (flexflag/evaluate.py). Raise it on a warm cache, where little is
# fetched; lower it if a step still stops on download failures.
W=${FLEXFLAG_WORKERS:-6}

# Caches derived from the datasets. They must go, because the datasets are rebuilt from
# live databases: the PDB grows, so the protein list moves between runs and a cached
# clustering or feature table can be stale without being wrong-looking.
rm -f results/external/pocket.csv results/robustness/per_protein.csv results/robustness/pockets.json
rm -f results/clusters.csv results/features.csv
rm -f results/external/clusters.csv results/external/features.csv

run scripts/01_build_dataset.py --workers "$W"
run scripts/02_train_eval.py
run scripts/03_pocket.py
run scripts/04_pocket_model.py
run scripts/05_external_dataset.py --workers "$W"
run scripts/06_external_eval.py
run scripts/07_export_rule.py
run scripts/08_robustness.py
run scripts/09_retest.py --workers "$W"
run scripts/10_p2rank.py --threads 12
run scripts/11_esm_embed.py
run scripts/12_esm_eval.py
run scripts/13_multipair.py --workers "$W"
run scripts/15_detect.py --workers "$W"
run -m pytest -q
echo "=== all done ($(date +%T))" | tee -a "$LOG"

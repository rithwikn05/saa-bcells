#!/usr/bin/env bash
# Run the analysis steps after 03_annotate_marrow.py in dependency order, stopping at the first
# failure. Usage: bash scripts/run_downstream.sh [first_step]   e.g. 07 resumes at MrVI.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=.venv/Scripts/python
[ -x "$PY" ] || PY=.venv/bin/python
steps=(04_bcells 05_states 05b_composition 07_mrvi 06_milo_pseudobulk 06b_ambient_flags 06c_gene_sets
       08_bcr_dynamics 07b_mrvi_axes 09_ccc 10_cd8_link)
start=${1:-04}
LOG=logs
[[ -n "${SMOKE_DOWNSTREAM:-}" ]] && LOG=logs_smoke  # keep the real run's logs
mkdir -p "$LOG"
running=0
for s in "${steps[@]}"; do
  [[ "$s" == "$start"* ]] && running=1
  [[ $running -eq 1 ]] || continue
  echo "== $s $(date +%H:%M:%S)"
  "$PY" -u "scripts/$s.py" > "$LOG/$s.log" 2>&1 || { echo "FAILED $s (see $LOG/$s.log)"; tail -20 "$LOG/$s.log"; exit 1; }
done
[[ $running -eq 1 ]] || { echo "no step matches '$start'"; exit 1; }
echo "== all done $(date +%H:%M:%S)"

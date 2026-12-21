#!/usr/bin/env bash
# Second queue (notes/job_queue.md, "Tonight queue"): runs after experiments/run_queue.sh. Usage: experiments/run_queue_tonight.sh [--dry-run]
# One job at a time, shortest first: (1) IS variance ratio TX, (2) IS variance ratio NY (ML fit, no plain run), then post-processing
# (3) cross_group_effect on the strata runs (skipped if strata_A_ml samples are missing). Each under ulimit -v 10 GB, 12 workers at most.
# A finished job (its marker file exists) is skipped. Status lines go to results/queue_status.txt (appended).
cd "$(dirname "$0")/.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DRY=0; [ "$1" = "--dry-run" ] && DRY=1
STATUS=results/queue_status.txt

run() {  # run <label> <marker file> <log> <needs files (space separated, or "")> <command...>
  local label=$1 marker=$2 log=$3 needs=$4; shift 4
  if [ $DRY -eq 1 ]; then echo "[$label] needs: ${needs:-none}; skip if exists $marker; df check; (ulimit -v 10000000; $* > $log 2>&1)"; return 0; fi
  if [ -f "$marker" ]; then echo "$label: skipped (done)" >> $STATUS; return 0; fi
  for f in $needs; do [ -e "$f" ] || { echo "$label: skipped, missing input $f" >> $STATUS; return 0; }; done
  local free; free=$(df -BG --output=avail /mnt/c | tail -1 | tr -dc 0-9)
  if [ "$free" -lt 5 ]; then echo "$label: stopped, /mnt/c free ${free} GB < 5 GB" >> $STATUS; return 1; fi
  local t0=$SECONDS
  (ulimit -v 10000000; "$@" > "$log" 2>&1); local rc=$?
  echo "$label: exit $rc, $((SECONDS - t0)) s, log $log" >> $STATUS
  [ $rc -ne 0 ] && tail -3 "$log" >> $STATUS
  return 0
}

for case in texas2k ny; do
  d=results/${case}_is_zone/ml
  run "isratio $case" $d/ratio_done $d.log "" bash -c "uv run python -m experiments.is_prod --case $case --proposal zone --families skewt --n 100000 --n-plain 0 --workers 12 --tag ml && uv run python experiments/is_ratio.py --zone-dir ${case}_is_zone/ml && touch $d/ratio_done"
done
run "cross_group strata" results/cross_group_effect_strata_A_ml/summary.md results/cross_group_strata.log \
  "results/ny_nested/strata_A_ml/samples.parquet results/texas2k_nested/strata_A_ml/samples.parquet" \
  uv run python -m experiments.cross_group_effect --tag strata_A_ml --out cross_group_effect_strata_A_ml --boot 200

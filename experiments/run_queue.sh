#!/usr/bin/env bash
# Queued long jobs of notes/job_queue.md, one after another. Usage: experiments/run_queue.sh [--dry-run] [subset] [jk10]   (default: both)
# Order: subset NY, subset TX, jk10 NY, jk10 TX (strictly one job at a time, in that order, shortest first; 12 workers each (user approved; the original strata_A_ml runs used 6)). A finished run (its nested.parquet exists) is skipped; no other resume.
# A failed job is logged and the next one runs (the jobs are independent). Status lines go to results/queue_status.txt.
cd "$(dirname "$0")/.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DRY=0; SEL=()
for a in "$@"; do [ "$a" = "--dry-run" ] && DRY=1 || SEL+=("$a"); done
[ ${#SEL[@]} -eq 0 ] && SEL=(subset jk10)
STATUS=results/queue_status.txt
[ $DRY -eq 0 ] && : > "$STATUS"

COMMON="--family skewt --nested-variants all --tail-mean --inner-is --is-target mix_bus --is-alpha 0.5 --corr-pairs log_s:inv_nu,bias:inv_nu --R 600 --n 100000 --strata-K 4 --workers 12"
# case seed plain R_strata
declare -A SEED=([ny]=20261900 [texas2k]=20261950)
declare -A RS=([ny]=1024,948,992,1456 [texas2k]=52,52,112,520)
declare -A PBUS=([ny]=1486,1493,651,818 [texas2k]=7293,7049,7337,6320)

job() {  # job <label> <case> <tag> <strata-n>
  local label=$1 case=$2 tag=$3 n=$4
  local out=results/${case}_nested/$tag log=results/${case}_nested/$tag.log
  local cmd="uv run python -m experiments.nested --case $case --seed ${SEED[$case]} $COMMON --strata-from results/${case}_nested/mixbus_T_B2000_ml --strata-n $n --R-strata ${RS[$case]} --price-buses ${PBUS[$case]} --tag $tag"
  if [ $DRY -eq 1 ]; then echo "[$label] df check; (ulimit -v 10000000; $cmd > $log 2>&1)"; return; fi
  if [ -f "$out/nested.parquet" ]; then echo "$label: skipped (done)" >> $STATUS; return; fi
  local free; free=$(df -BG --output=avail /mnt/c | tail -1 | tr -dc 0-9)
  if [ "$free" -lt 5 ]; then echo "$label: stopped, /mnt/c free ${free} GB < 5 GB" >> $STATUS; return 1; fi
  local t0=$SECONDS
  (ulimit -v 10000000; $cmd > "$log" 2>&1); local rc=$?
  echo "$label: exit $rc, $((SECONDS - t0)) s, log $log" >> $STATUS
  [ $rc -ne 0 ] && tail -3 "$log" >> $STATUS
  return 0
}

for s in "${SEL[@]}"; do
  case $s in
    subset) job "subset NY" ny strata_A_ml_subset200 200 || break; job "subset TX" texas2k strata_A_ml_subset200 200 || break ;;
    jk10) job "jk10 NY" ny strata_A_ml_jk10 2000 || break; job "jk10 TX" texas2k strata_A_ml_jk10 2000 || break ;;
    *) echo "unknown job $s (subset, jk10)"; exit 2 ;;
  esac
done

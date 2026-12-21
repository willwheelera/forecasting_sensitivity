#!/bin/bash
# Reserve-curve reruns, job_queue items 1-8, three groups (each <= 12 GB). Started 12-18 off-hours.
cd /home/wwheele1/forecasting_sensitivity
L=results/runlogs_1218
run(){ name=$1; shift; echo "$(date +%T) start $name" >> $L/status.txt
  (ulimit -v 10000000; "$@") > $L/$name.log 2>&1; echo "$(date +%T) end $name rc=$?" >> $L/status.txt; }
# group 1
( run cg_ny uv run python -m experiments.cross_group_effect --cases ny --scarcity iso --boot 200
  run cg_tx uv run python -m experiments.cross_group_effect --cases texas2k --scarcity iso --fast-start-mw 6000 --boot 200 ) &
run fam_ny uv run python experiments/family_paired.py --case ny --scarcity iso --workers 3 &
wait
# group 2
run fam_tx uv run python experiments/family_paired.py --case texas2k --scarcity iso --fast-start-mw 6000 --workers 4 &
run boot_ny uv run python -m experiments.ny_bootstrap --case ny --scarcity iso --B 2000 --tail --step2 &
run boot_tx uv run python -m experiments.ny_bootstrap --case texas2k --scarcity iso --fast-start-mw 6000 --B 2000 &
wait
# group 3
run is_ny uv run python -m experiments.is_prod --case ny --proposal zone --families skewt --n 100000 --n-plain 0 --workers 8 --tag ml --scarcity iso &
run is_tx uv run python -m experiments.is_prod --case texas2k --proposal zone --families skewt --n 100000 --n-plain 0 --workers 8 --tag ml --scarcity iso --fast-start-mw 6000 &
wait
echo "$(date +%T) all done" >> $L/status.txt

#!/usr/bin/env bash
# One job on UVM's VACC: run the module named by JOB_MODULE (experiments.<name>) against the
# case named by JOB_CASE (ny or texas2k); any further arguments go to the module.
#
# Submitted by `experiments/cluster/submit.py`, whose settings block holds every decision:
# jobs, partition, cores, walltimes.  Each job is a single task on one node; the node is
# filled by the module's own worker pool (--workers), sized there by memory, not cores.
#
# Optional environment (exported before submitting, passed on by --export=ALL):
#   JOB_UV_WITH   e.g. gurobipy==14.0.0 -- run with that package instead of the locked one.

#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=2G
#SBATCH --output=results/slurm/%x-%j.out
#SBATCH --error=results/slurm/%x-%j.out

set -euo pipefail
module load gurobi

# Workers are single-threaded Gurobi processes, so numpy's BLAS must stay single-threaded
# too or the pools oversubscribe the node.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"

# --no-sync: the environment is built once on the login node by `uv sync`, so a compute
# node without network fails here in seconds rather than mid-job.  With JOB_UV_WITH set,
# the overlay environment must also have been built on the login node (see README.md).
#
# -u: stdout to a file is block-buffered, so a job killed outright (walltime, memory, node
# failure) would leave an empty .out; unbuffered output shows how far it got.
WITH=()
if [[ -n "${JOB_UV_WITH:-}" ]]; then WITH=(--with "$JOB_UV_WITH"); fi
uv run --no-sync ${WITH[@]+"${WITH[@]}"} python -u -m "$JOB_MODULE" --case "$JOB_CASE" "$@"

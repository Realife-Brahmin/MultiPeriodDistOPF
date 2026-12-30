#!/usr/bin/env bash
# Runs limits_at_optimum.jl on every DDP solution kept by the lossy campaign, one CSV a job folder.
#   sbatch -p kamiak -n1 -c8 --mem=48G -t 1:00:00 run_limits.sh [campaign folder] [output folder]
set -uo pipefail
C=${1:-$HOME/kamiak_jobs/lossy_campaign_dec28}; O=$SLURM_SUBMIT_DIR/${2:-limits}; mkdir -p "$O"
export JULIA_DEPOT_PATH=$HOME/kamiak_jobs/block_value_nov17/julia-depot JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one() {
  d=$1; P=$C/$d/repo/problems/mpopf/spar_ddp
  "$HOME/opt/julia-1.12.7/bin/julia" --startup-file=no --project="$P" "$SLURM_SUBMIT_DIR/limits_at_optimum.jl" "$P" \
    $(ls "$P"/results/kkt_ordering/captures/solutions/sol_parsim_*.jls) > "$O/$d.csv" 2> "$O/$d.err"
}
export -f one; export C O
ls "$C" | while read d; do [ -d "$C/$d/repo" ] && echo "$d"; done | xargs -P 8 -I{} bash -c 'one {}'
date -Is > "$O/finished"

#!/usr/bin/env bash
# Chronological OpenDSS replay of the saved November campaign dispatches (repeat 1),
# with lossless batteries and with the decks' 95% efficiencies. No optimization.
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C"
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=$HOME/kamiak_jobs/block_value_nov17/julia-depot
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 REDUCED_PROFILE=periodic CHRONO_REPO_ROOT=$C/repo TMPDIR=$C/tmp
unset NO_COLOR FORCE_COLOR; mkdir -p tmp logs
{ date -Is; hostname; julia --version; } > hardware.txt
sha256sum $(cut -d' ' -f3 cases.txt | sort -u) > inputs.sha256
one(){ julia --startup-file=no --project=repo/problems/mpopf/spar_ddp opendss_chronological.jl "$1" "$2" "$3" "$4" "$5" > "logs/$4_$5.log" 2>&1; grep -h OPENDSS_CHRONOLOGICAL "logs/$4_$5.log" >> summary.txt || echo "FAILED $4 $5" >> summary.txt; }
export -f one
: > summary.txt
xargs -a cases.txt -P "$SLURM_CPUS_PER_TASK" -L1 bash -c 'one "$@"' _
date -Is > finished

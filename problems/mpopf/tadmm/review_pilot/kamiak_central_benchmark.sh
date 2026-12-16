#!/usr/bin/env bash
# Centralized MOSEK vs Ipopt/MA57 on ONE exclusive node: every configuration in its own Julia
# process, run one after another (nothing else on the node), each with a warm-up and
# BENCH_REPS timed solves on freshly built models (central_benchmark.jl). Then every rep-1
# dispatch is replayed in OpenDSS, and central_benchmark_summary.py writes summary.csv/.md.
# usage: kamiak_central_benchmark.sh <campaign dir> system T label
# Configurations (name:solver:threads:rel_gap:pfeas:dfeas:screen), override with BENCH_ARMS:
#   ipopt_scr     Ipopt/MA57 as in the paper (screened as TADMM_SCREEN)
#   ipopt_full    Ipopt/MA57 without the optional screens (TADMM_SCREEN=substation only)
#   msk_fast_*    MOSEK as in the reported fast run (Dec 7): gap 1e-8, pfeas 1e-8, dfeas 1e-7
#   msk_mid_*     1e-9 on all three; msk_tight_* 1e-10 on all three (the Dec 4 msk64c setting)
#   *_t1 one thread (pinned to one core, as Ipopt), *_t64 the whole node
#   *_scr         MOSEK on the screened model (ieee123, large10k; on med2522 the screens
#                 drop nothing from the conic model)
set -euo pipefail
C=$(realpath "$1"); SYS=$2; T=$3; LABEL=$4
P=problems/mpopf/tadmm/review_pilot
OUT="$C/results/${SYS}_T${T}_${LABEL}_${SLURM_JOB_ID}"
[[ ! -e "$OUT" ]] || { echo "Refusing overwrite: $OUT"; exit 2; }
mkdir -p "$OUT"; cd "$C/source"
export PATH=/home/aryan.jha/opt/julia-1.12.4/bin:$PATH
D=/home/aryan.jha/kamiak_jobs
export JULIA_DEPOT_PATH="$D/tadmm_sc_nov24_solvers/julia-depot:$D/tadmm_review_nov11_large10k_interim_ice/julia-depot:$D/tadmm_review_nov08_horizon_sweep/julia-depot:$D/tadmm_review_nov08_watchdog_rho/julia-depot:$D/tadmm_review_nov07_accuracy_fix/julia-depot:$D/tadmm_review_nov07_parallel/julia-depot:$D/tadmm_review_nov07_v2/julia-depot:$D/tree_ablation_oct20_campaign_v2/julia-depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY LD_PRELOAD SC_AC CONIC_FEASTOL CONIC_QCPTOL CONIC_TOL SC_CENTRAL_CSCD
LIB=$HOME/opt/hsl-private/install/ma57-3.11.3-metis/lib/libma57.so
export LD_LIBRARY_PATH=$HOME/opt/hsl-private/deps${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export TADMM_LINEAR_SOLVER=ma57 TADMM_IPOPT_OPTIONS="hsllib=$LIB;linear_system_scaling=none;ma57_pivot_order=2"
export TADMM_CB_PROFILE=july SC_ETA=0.95 REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=0
export CONIC_OBJ_SCALE=auto CONIC_PB_EPI=1 SC_CONIC_CONE=rsoc
case $SYS in ieee2522C_1ph) SCREEN=substation,ell;; *) SCREEN=substation,vupper,ell;; esac
REPS=${BENCH_REPS:-3}
DEFAULT="ipopt_scr:ipopt:1:-:-:-:paper msk_fast_t64:mosek:64:1e-8:1e-8:1e-7:0 msk_fast_t1:mosek:1:1e-8:1e-8:1e-7:0 ipopt_full:ipopt:1:-:-:-:none msk_tight_t64:mosek:64:1e-10:1e-10:1e-10:0 msk_tight_t1:mosek:1:1e-10:1e-10:1e-10:0 msk_mid_t64:mosek:64:1e-9:1e-9:1e-9:0 msk_mid_t1:mosek:1:1e-9:1e-9:1e-9:0"
[[ $SYS == ieee2522C_1ph ]] || DEFAULT="$DEFAULT msk_fast_t64_scr:mosek:64:1e-8:1e-8:1e-7:1 msk_tight_t64_scr:mosek:64:1e-10:1e-10:1e-10:1"
ARMS=${BENCH_ARMS:-$DEFAULT}
CPU1=$(python3 -c 'import os; print(sorted(os.sched_getaffinity(0))[2])')   # the one core of every 1-thread arm
{ hostname; date -Is; lscpu; free -g; taskset -pc $$; scontrol show job "$SLURM_JOB_ID"; echo "REPS=$REPS CPU1=$CPU1"; echo "ARMS=$ARMS";
  env | sort | grep -E '^(OMP_|OPENBLAS_|MKL_|JULIA_|TADMM_|SC_|CONIC_|REDUCED_|TERMINAL_|LD_LIBRARY_PATH|MOSEK|MSK)'; } > "$OUT/allocation.txt"
DATA=problems/mpopf/spar_ddp/results/network_filterddp/network_data_${SYS}_T${T}_periodic.jls
sha256sum "$P/central_benchmark.jl" "$P/conic_baseline.jl" "$P/model.jl" "$P/central_benchmark_summary.py" "$P/run_sequential_dss.jl" \
  "$P/conic_env/Manifest.toml" "$P/conic_env/Project.toml" "$0" "$LIB" "$DATA" > "$OUT/sources.sha256"
cp "$P/central_benchmark.jl" "$P/central_benchmark_summary.py" "$0" "$OUT/" 2>/dev/null || true
[[ -f SOURCE_COMMIT ]] && cp SOURCE_COMMIT "$OUT/"

for a in $ARMS; do
 IFS=: read -r name solver th gap pf df scr <<< "$a"
 dir="$OUT/$name"; mkdir -p "$dir"
 envs=(BENCH_THREADS=$th BENCH_GAP=$gap BENCH_PFEAS=$pf BENCH_DFEAS=$df)
 if [[ $solver == ipopt ]]; then
  [[ $scr == paper ]] && envs+=(TADMM_SCREEN=$SCREEN) || envs+=(TADMM_SCREEN=substation)
 else
  envs+=(TADMM_SCREEN=$SCREEN CONIC_SCREEN=$scr)
 fi
 pin=(); [[ $th == 1 ]] && pin=(taskset -c "$CPU1")
 echo "PHASE $name start $(date -Is) ${envs[*]} ${pin[*]}"
 printf '%s\n' "${envs[@]}" > "$dir/settings.env"
 tick=$(date +%s.%N)
 env "${envs[@]}" "${pin[@]}" julia --startup-file=no --project="$P/conic_env" "$P/central_benchmark.jl" "$SYS" "$T" "$dir" "$solver" "$REPS" \
   > "$dir/solve.log" 2> "$dir/solve.err" || echo "ARM $name: julia exited with an error, see $dir/solve.err"
 echo "process_wall_s=$(python3 -c "import time; print(round(time.time()-$tick,2))")" >> "$dir/settings.env"
 grep -E "^BENCH" "$dir/solve.log" | sed "s/^/$name /" || true
 echo "PHASE $name end $(date -Is)"
done

echo "PHASE opendss start $(date -Is)"
for a in $ARMS; do
 name=${a%%:*}; f="$OUT/$name"
 [[ -s $f/central_dispatch.jls ]] || { echo "OPENDSS $name: no dispatch"; continue; }
 ln -sf ../instance.jls "$f/instance.jls"
 ( SEQUENTIAL_DSS_GZIP=1 julia --startup-file=no --project="$P" "$P/run_sequential_dss.jl" "$f/instance.jls" "$f/central_dispatch.jls" "$f/central_sequential" model > "$f/central_opendss.log" 2>&1 \
   || echo "OPENDSS $name: replay failed, see $f/central_opendss.log" ) &
done
wait
for a in $ARMS; do name=${a%%:*}; grep -h SEQUENTIAL_DSS "$OUT/$name/central_opendss.log" 2>/dev/null | sed "s/^/OPENDSS $name: /" || true; done
echo "PHASE opendss end $(date -Is)"
python3 "$P/central_benchmark_summary.py" "$OUT" || echo "SUMMARY failed"
date -Is > "$OUT/COMPLETE"

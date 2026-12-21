#!/usr/bin/env bash
# Matched solver comparison on ONE allocation (one exclusive node), for the solver in
# SC_STAGE_SOLVER (gurobi, mosek or ipopt; default ipopt). Generalizes
# kamiak_gurobi_matched.sh, which produced the Gurobi column of Table VIII.
#  gurobi, mosek: centralized conic solve with one thread and with the whole node
#    (CONIC_GMT_THREADS, default all CPUs of the allocation), then tADMM with W
#    single-threaded workers, its reference objective taken from the one-thread solve.
#  ipopt: MA57 is serial, so there is one centralized arm: the lean driver's own centralized
#    Ipopt solve, timed in the same process before tADMM (as in the earlier Ipopt columns).
# Same node, CPUs, memory, model, inputs; each run sampled for memory, each dispatch
# replayed in OpenDSS and checked for active limits and cone tightness.
# usage: kamiak_solver_matched.sh C system T label
set -euo pipefail
C=$(realpath "$1"); SYS=$2; T=$3; LABEL=$4
P=problems/mpopf/tadmm/review_pilot
OUT="$C/results/${SYS}_T${T}_${LABEL}_${SLURM_JOB_ID}"
[[ ! -e "$OUT" ]] || { echo "Refusing overwrite: $OUT"; exit 2; }
mkdir -p "$OUT"; cd "$C/source"
export PATH=/home/aryan.jha/opt/julia-1.12.4/bin:$PATH
D=/home/aryan.jha/kamiak_jobs
export JULIA_DEPOT_PATH="$C/julia-depot:$D/tadmm_review_nov11_large10k_interim_ice/julia-depot:$D/tadmm_review_nov08_horizon_sweep/julia-depot:$D/tadmm_review_nov08_watchdog_rho/julia-depot:$D/tadmm_review_nov07_accuracy_fix/julia-depot:$D/tadmm_review_nov07_parallel/julia-depot:$D/tadmm_review_nov07_v2/julia-depot:$D/tree_ablation_oct20_campaign_v2/julia-depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY LD_PRELOAD
LIB=$HOME/opt/hsl-private/install/ma57-3.11.3-metis/lib/libma57.so
export LD_LIBRARY_PATH=$HOME/opt/hsl-private/deps${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export TADMM_LINEAR_SOLVER=ma57
export TADMM_IPOPT_OPTIONS="hsllib=$LIB;linear_system_scaling=none;ma57_pivot_order=2"
export TADMM_CB_PROFILE=${TADMM_CB_PROFILE:-july}
export SC_ETA=${SC_ETA:-0.95}
case $SYS in
 ieee2522C_1ph) SCREEN=substation,ell;;
 ieee9500xf_sub1_1ph|smartds_p1u_xf_sub1_1ph) SCREEN=substation,ell; export SC_REPAIR_MAX_ITER=${SC_REPAIR_MAX_ITER:-3000};;
 *) SCREEN=substation,vupper,ell;;
esac
export TADMM_SCREEN=${TADMM_SCREEN:-$SCREEN}
export REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=0
S=${SC_STAGE_SOLVER:-ipopt}
case $S in gurobi|mosek) CONIC=1;; ipopt) CONIC=0; unset SC_STAGE_SOLVER;; *) echo "SC_STAGE_SOLVER must be gurobi, mosek or ipopt"; exit 2;; esac
NCPU=$(python3 -c 'import os; print(len(os.sched_getaffinity(0)))')
LAST=$(python3 -c 'import os; print(max(os.sched_getaffinity(0)))')
# tADMM: the coordinator and W single-threaded workers on their own CPUs, the sampler on the last.
export SC_NWORKERS=${SC_NWORKERS:-$((NCPU-2))} SC_RHO=${SC_RHO:-2:0.0625:20} SC_BALANCE=${SC_BALANCE:-2}
GMT=${CONIC_GMT_THREADS:-$NCPU}
PROJECT=$P/conic_env; [[ $CONIC == 1 ]] || PROJECT=$P
{ hostname; date -Is; lscpu; free -g; taskset -pc $$; scontrol show job "$SLURM_JOB_ID"; echo "NCPU=$NCPU GMT=$GMT"; echo "SOLVER=$S"; env | grep -E '^(OMP_|OPENBLAS_|JULIA_|TADMM_|SC_|CONIC_|GRB_|MSK|MOSEK)'; } > "$OUT/allocation.txt"
sha256sum "$P"/storage_coordinator*.jl "$P/model.jl" "$P/conic_baseline.jl" "$0" "problems/mpopf/spar_ddp/results/network_filterddp/network_data_${SYS}_T${T}_periodic.jls" > "$OUT/sources.sha256"

# Run one Julia process with the memory sampler on the last CPU; phase stamps go to its log.
sampled() {  # sampled dir log -- command...
 local dir=$1 log=$2; shift 3
 "$@" > "$dir/$log" 2> "$dir/${log%.log}.err" &
 local pid=$!
 taskset -c "$LAST" python3 "$P/sample_memory.py" sample "$pid" "$dir/memory_samples.csv" "${SC_SAMPLE_S:-2}" &
 local rc=0; wait "$pid" || rc=$?
 python3 "$P/sample_memory.py" summarize "$dir/memory_samples.csv" "$dir/$log" > "$dir/memory_summary.txt" 2>&1 || true
 return $rc
}

# 1-2. Centralized conic solve: one thread, then the whole allocation. Each does a warm-up
# solve and a timed solve on a fresh model; Gurobi's own log covers the timed solve only.
ARMS=""; [[ $CONIC == 1 ]] && ARMS=${SC_MATCHED_ARMS-"g1 gmt"}   # SC_MATCHED_ARMS="" skips them (give SC_REFERENCE)
for arm in $ARMS; do
 dir="$OUT/central_$arm"; mkdir -p "$dir"
 th=1; [[ $arm == gmt ]] && th=$GMT
 echo "PHASE central_$arm start $(date -Is) threads=$th"
 sampled "$dir" solve.log -- env CONIC_THREADS=$th CONIC_GRB_LOG="$dir/gurobi_timed.log" \
  julia --startup-file=no --project="$PROJECT" "$P/conic_baseline.jl" "$SYS" "$T" "$dir" "$S" \
  || echo "CENTRAL $arm: julia exited with an error, see $dir/solve.err"
 grep -E "^CONIC" "$dir/solve.log" | sed "s/^/CENTRAL $arm /" || true
 grep -hiE "thread count|using up to" "$dir/gurobi_timed.log" | sed "s/^/CENTRAL $arm GUROBI /" || true
 sed "s/^/CENTRAL $arm MEMORY /" "$dir/memory_summary.txt" || true
 echo "PHASE central_$arm end $(date -Is)"
done

# 3. tADMM, single-threaded workers. Conic: the reference objective is the one-thread solve,
# so the driver skips its own (Ipopt) centralized solve. Ipopt: the driver solves the
# centralized problem itself first (timed, saved as central_dispatch.jls).
REF=""
if [[ $CONIC == 1 ]]; then
 REF=$(grep -oE "^CONIC solver=$S status=[A-Z_]+ .*objective=[0-9.eE+-]+" "$OUT/central_g1/solve.log" | grep -oE "objective=[0-9.eE+-]+" | cut -d= -f2 || true)
 [[ -n $REF ]] || REF=$(grep -oE "objective=[0-9.eE+-]+" "$OUT/central_gmt/solve.log" | head -1 | cut -d= -f2 || true)
 [[ -n $REF ]] && export SC_REFERENCE=$REF
fi
echo "PHASE tadmm start $(date -Is) W=$SC_NWORKERS reference=${REF:-none}"
sampled "$OUT" solve.log -- julia --threads=1 --startup-file=no --project="$PROJECT" "$P/storage_coordinator_lean.jl" "$SYS" "$T" "$OUT" \
 || echo "TADMM: julia exited with an error, see $OUT/solve.err"
grep -E 'CENTRAL|CASE|SC_LEAN|SC_CONVERGED|SC_REPAIR_NO|SC_SUMMARY|SC_WARNING|SC_CHECK_FAILED' "$OUT/solve.log" | sed "s/^/TADMM /" || true
sed "s/^/TADMM MEMORY /" "$OUT/memory_summary.txt" || true
echo "PHASE tadmm end $(date -Is)"

# 4. OpenDSS replay and active-limit / cone statistics of every dispatch.
for arm in $ARMS; do
 dir="$OUT/central_$arm"
 [[ -s $dir/${S}_dispatch.jls ]] && ln -sf ${S}_dispatch.jls "$dir/central_dispatch.jls"
 [[ -s $OUT/instance.jls ]] && ln -sf ../instance.jls "$dir/instance.jls"
done
replay() {  # replay folder dispatch-name tag
 local f=$1 n=$2 tag=$3
 [[ -s "$f/${n}_dispatch.jls" && -s "$f/instance.jls" ]] || { echo "OPENDSS $tag: no dispatch or instance"; return; }
 SEQUENTIAL_DSS_GZIP=1 julia --startup-file=no --project="$P" "$P/run_sequential_dss.jl" "$f/instance.jls" "$f/${n}_dispatch.jls" "$f/${n}_sequential" model > "$f/${n}_opendss.log" 2>&1 || echo "OPENDSS $tag: replay failed, see $f/${n}_opendss.log"
 grep -h SEQUENTIAL_DSS "$f/${n}_opendss.log" | sed "s/^/OPENDSS $tag: /" || true
}
echo "PHASE opendss start $(date -Is)"
for arm in $ARMS; do replay "$OUT/central_$arm" central central_$arm; done
[[ $CONIC == 1 ]] || replay "$OUT" central central_ipopt
replay "$OUT" converged tadmm
BDIRS=""; for arm in $ARMS; do BDIRS="$BDIRS $OUT/central_$arm"; done
julia --startup-file=no --project="$P" "$P/binding_stats.jl" "$OUT/binding.csv" $BDIRS "$OUT" > "$OUT/binding.log" 2>&1 && sed "s/^/BINDING /" "$OUT/binding.csv" || echo "BINDING: failed, see binding.log"
echo "PHASE opendss end $(date -Is)"
date -Is > "$OUT/COMPLETE"

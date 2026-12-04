#!/usr/bin/env bash
# Centralized MOSEK (one thread, conic tolerances 1e-10) on one system and horizon, under the exact
# reformulations of conic_baseline.jl: objective scaling (CONIC_OBJ_SCALE=auto), per-battery epigraph
# cones (CONIC_PB_EPI=1), and both. Each variant on its own core, each dispatch replayed in OpenDSS.
# Timings are indicative only (three solves share the node).
# usage (from the campaign folder): sbatch ... kamiak_central_mosek_probe.sh <campaign dir> system T
set -euo pipefail
C=$1; SYS=$2; T=$3
OUT=$C/results/central_mosek_probe_${SYS}_T${T}_${SLURM_JOB_ID}; mkdir -p "$OUT"
cd "$C/source"
P=problems/mpopf/tadmm/review_pilot
export PATH=/home/aryan.jha/opt/julia-1.12.4/bin:$PATH
D=/home/aryan.jha/kamiak_jobs
export JULIA_DEPOT_PATH="$C/julia-depot:$D/tadmm_review_nov11_large10k_interim_ice/julia-depot:$D/tadmm_review_nov08_horizon_sweep/julia-depot:$D/tadmm_review_nov08_watchdog_rho/julia-depot:$D/tadmm_review_nov07_accuracy_fix/julia-depot:$D/tadmm_review_nov07_parallel/julia-depot:$D/tadmm_review_nov07_v2/julia-depot:$D/tree_ablation_oct20_campaign_v2/julia-depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR
export TADMM_CB_PROFILE=july SC_ETA=0.95 REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=0
export TADMM_SCREEN=substation,vupper,ell; [[ $SYS == ieee2522C_1ph ]] && export TADMM_SCREEN=substation,ell
export CONIC_THREADS=1 CONIC_QCPTOL=1e-10
i=0
# name:scale:epi
for v in scale:auto:0 epi:1:1 scale_epi:auto:1; do
  IFS=: read -r name scale epi <<< "$v"
  mkdir -p "$OUT/$name"
  ( export CONIC_OBJ_SCALE=$scale CONIC_PB_EPI=$epi
    taskset -c $(python3 -c "import os; print(sorted(os.sched_getaffinity(0))[$i])") \
    julia --startup-file=no --project="$P/conic_env" "$P/conic_baseline.jl" "$SYS" "$T" "$OUT/$name" mosek > "$OUT/$name/solve.log" 2>&1
    f=$OUT/$name; [[ -s $f/mosek_dispatch.jls ]] && ln -sf mosek_dispatch.jls "$f/central_dispatch.jls"
    inst=$(ls "$f"/instance.jls 2>/dev/null || true)
    [[ -n $inst ]] || ln -sf "$C/results/large10kC_1ph_T96_msk64g_32005497/instance.jls" "$f/instance.jls"
    SEQUENTIAL_DSS_GZIP=1 julia --startup-file=no --project="$P" "$P/run_sequential_dss.jl" "$f/instance.jls" "$f/central_dispatch.jls" "$f/central_sequential" model > "$f/central_opendss.log" 2>&1 || true
  ) &
  i=$((i+1))
done
wait
for name in scale epi scale_epi; do
  echo "== $name"; grep -h "^CONIC" "$OUT/$name/solve.log" || tail -3 "$OUT/$name/solve.log"
  grep -h "SEQUENTIAL_DSS" "$OUT/$name/central_opendss.log" || true
  grep -rhoE "max_substation_difference_kw = [0-9.e+-]+|opf_state_agreement_pass = [a-z]+" "$OUT/$name/central_sequential" 2>/dev/null | tr "\n" " "; echo
done

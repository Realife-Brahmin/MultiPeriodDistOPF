#!/usr/bin/env bash
# MOSEK repair cone tolerance on large10k T=96 (Table VIII footnote a: OpenDSS off by 0.6 kW):
# the repair of sampled periods, from the battery schedule the earlier MOSEK run repaired, at the
# default interior-point tolerance (1e-8) and at 1e-10 and 1e-12, with and without the shifted
# objective. Uses repair_tol_probe.jl from the campaign folder.
# usage (from the campaign folder): sbatch ... kamiak_repair_tol_probe_mosek.sh <campaign dir>
set -euo pipefail
C=$1
R=$C/results/large10kC_1ph_T96_mskloss_w96_n2_31958234
OUT=$C/results/msk_repair_probe_${SLURM_JOB_ID}; mkdir -p "$OUT"
cd "$C/source"
export RP=$PWD/problems/mpopf/tadmm/review_pilot
export PATH=/home/aryan.jha/opt/julia-1.12.4/bin:$PATH
D=/home/aryan.jha/kamiak_jobs
export JULIA_DEPOT_PATH="$C/julia-depot:$D/tadmm_review_nov11_large10k_interim_ice/julia-depot:$D/tadmm_review_nov08_horizon_sweep/julia-depot:$D/tadmm_review_nov08_watchdog_rho/julia-depot:$D/tadmm_review_nov07_accuracy_fix/julia-depot:$D/tadmm_review_nov07_parallel/julia-depot:$D/tadmm_review_nov07_v2/julia-depot:$D/tree_ablation_oct20_campaign_v2/julia-depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR
export SC_STAGE_SOLVER=mosek SC_PIN_NET=1 TADMM_SCREEN=substation,vupper,ell REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=0
export TADMM_CB_PROFILE=july SC_ETA=0.95 SC_CONIC_OBJ_SCALE=auto
WORST=$(julia --startup-file=no --project="$RP" "$C/worst_cone_periods.jl" "$R/instance.jls" "$R/converged_dispatch.jls" 4)
PERIODS="1,25,49,73,$WORST"
echo "periods $PERIODS" | tee "$OUT/periods.txt"
i=0
for shift in 1 0; do
  for tol in strict 1e-10 1e-12; do
    opts=""; [[ $tol != strict ]] && opts="MSK_DPAR_INTPNT_CO_TOL_REL_GAP=$tol;MSK_DPAR_INTPNT_CO_TOL_PFEAS=$tol;MSK_DPAR_INTPNT_CO_TOL_DFEAS=$tol"
    ( export SC_CONIC_OBJ_SHIFT=$shift
      [[ -n $opts ]] && export SC_CONIC_REPAIR_OPTS=$opts
      taskset -c $(python3 -c "import os; print(sorted(os.sched_getaffinity(0))[$i])") \
      julia --startup-file=no --project="$RP/conic_env" "$C/repair_tol_probe.jl" "$R/instance.jls" "$R/repair_snapshots/k58.jls" "$PERIODS" > "$OUT/probe_shift${shift}_$tol.log" 2>&1 ) &
    i=$((i+1))
  done
done
wait
grep -H PROBE "$OUT"/probe_*.log | sed "s|$OUT/||"

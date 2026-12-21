#!/usr/bin/env bash
# MOSEK period-solve accuracy on large10k T=96: battery powers from one period solve under each
# candidate stage setting, against a 1e-12 reference. One process per variant, one core each.
# usage (from the campaign folder): sbatch ... kamiak_stage_noise_probe.sh <campaign dir>
set -euo pipefail
C=$1
R=$C/results/large10kC_1ph_T96_mskloss_w96_n2_31958234
OUT=$C/results/stage_noise_probe_${SLURM_JOB_ID}; mkdir -p "$OUT"
cd "$C/source"
export RP=$PWD/problems/mpopf/tadmm/review_pilot
export PATH=/home/aryan.jha/opt/julia-1.12.4/bin:$PATH
D=/home/aryan.jha/kamiak_jobs
export JULIA_DEPOT_PATH="$C/julia-depot:$D/tadmm_review_nov11_large10k_interim_ice/julia-depot:$D/tadmm_review_nov08_horizon_sweep/julia-depot:$D/tadmm_review_nov08_watchdog_rho/julia-depot:$D/tadmm_review_nov07_accuracy_fix/julia-depot:$D/tadmm_review_nov07_parallel/julia-depot:$D/tadmm_review_nov07_v2/julia-depot:$D/tree_ablation_oct20_campaign_v2/julia-depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR
export SC_STAGE_SOLVER=mosek SC_PIN_NET=1 TADMM_SCREEN=substation,vupper,ell REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=0
export TADMM_CB_PROFILE=july SC_ETA=0.95
PERIODS=1,4,5,19,49,71,86      # 4, 5, 19, 71, 86: where the 1e-8 run's largest residual sat
RHOS=143.99,4433.32            # rho at the first and the last iteration of that run
# name  CONIC_TOL  OBJ_SHIFT  OBJ_SCALE  PB_EPI
VARIANTS="ref_epi:1e-12:1:auto:1 ref_quad:1e-12:1:auto:0 msk8:1e-8:0:1:0 msk8_scale:1e-8:0:auto:0 loss8:1e-8:1:auto:0 loss6:1e-6:1:auto:0 epi8:1e-8:0:auto:1 epi6:1e-6:0:auto:1 epi8_shift:1e-8:1:auto:1"
i=0
for v in $VARIANTS; do
  IFS=: read -r name tol shift scale epi <<< "$v"
  ( export CONIC_TOL=$tol SC_CONIC_OBJ_SHIFT=$shift SC_CONIC_OBJ_SCALE=$scale SC_CONIC_PB_EPI=$epi
    taskset -c $(python3 -c "import os; print(sorted(os.sched_getaffinity(0))[$i])") \
    julia --startup-file=no --project="$RP/conic_env" "$RP/stage_noise_probe.jl" "$R/instance.jls" "$R/repair_snapshots/k58.jls" \
      "$PERIODS" "$RHOS" "$OUT/$name.jls" > "$OUT/$name.log" 2>&1 ) &
  i=$((i+1))
done
wait
cd "$OUT"
for ref in ref_epi ref_quad; do
  echo "== against $ref"
  julia --startup-file=no "$RP/stage_noise_compare.jl" $ref.jls $(ls *.jls | grep -v "^$ref.jls") 2>&1 | tee -a compare.txt
done

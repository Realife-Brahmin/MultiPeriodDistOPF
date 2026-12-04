#!/usr/bin/env bash
# MOSEK at tighter tolerances inside the tADMM iterations, large10k T=96: how far the period solves'
# battery powers and the battery step's z sit from 1e-12 references, at the state where the
# matched run (msk64g) stalled (its k145 snapshot, rho 4433). One process per tolerance.
# usage (from the campaign folder): sbatch ... kamiak_tolerance_probe.sh <campaign dir>
set -euo pipefail
C=$1
R=$C/results/large10kC_1ph_T96_msk64g_32005497; S=$R/repair_snapshots/k145.jls
OUT=$C/results/tolerance_probe_${SLURM_JOB_ID}; mkdir -p "$OUT"
cd "$C/source"
export RP=$PWD/problems/mpopf/tadmm/review_pilot
export PATH=/home/aryan.jha/opt/julia-1.12.4/bin:$PATH
D=/home/aryan.jha/kamiak_jobs
export JULIA_DEPOT_PATH="$C/julia-depot:$D/tadmm_review_nov11_large10k_interim_ice/julia-depot:$D/tadmm_review_nov08_horizon_sweep/julia-depot:$D/tadmm_review_nov08_watchdog_rho/julia-depot:$D/tadmm_review_nov07_accuracy_fix/julia-depot:$D/tadmm_review_nov07_parallel/julia-depot:$D/tadmm_review_nov07_v2/julia-depot:$D/tree_ablation_oct20_campaign_v2/julia-depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR
export SC_STAGE_SOLVER=mosek SC_PIN_NET=1 TADMM_SCREEN=substation,vupper,ell REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=0
export TADMM_CB_PROFILE=july SC_ETA=0.95 SC_CONIC_OBJ_SCALE=auto SC_CONIC_OBJ_SHIFT=0
PERIODS=19,22,27,28,31,49,71   # 19-31: largest residual at the snapshot
RHO=4433.32
CHUNKS=1,15,30,45,60           # W = 62 strided chunks, as in the run
i=0
for tol in 1e-12 1e-10 1e-9 1e-8; do
  core() { python3 -c "import os; print(sorted(os.sched_getaffinity(0))[$1])"; }
  ( export CONIC_TOL=$tol
    taskset -c $(core $i) julia --startup-file=no --project="$RP/conic_env" "$RP/stage_noise_probe.jl" "$R/instance.jls" "$S" "$PERIODS" "$RHO" "$OUT/stage_$tol.jls" > "$OUT/stage_$tol.log" 2>&1 ) &
  ( export CONIC_TOL=$tol
    taskset -c $(core $((i+4))) julia --startup-file=no --project="$RP/conic_env" "$RP/coord_noise_probe.jl" "$R/instance.jls" "$S" 62 "$CHUNKS" "$OUT/coord_$tol.jls" > "$OUT/coord_$tol.log" 2>&1 ) &
  i=$((i+1))
done
wait
cd "$OUT"
julia --startup-file=no "$RP/stage_noise_compare.jl" stage_1e-12.jls stage_1e-10.jls stage_1e-9.jls stage_1e-8.jls 2>&1 | tee compare.txt
julia --startup-file=no -e '
using Serialization, Printf
ref=deserialize("coord_1e-12.jls")
for f in ("coord_1e-10.jls","coord_1e-9.jls","coord_1e-8.jls")
    r=deserialize(f); e=maximum(maximum(abs.(r.rows[w].z.-ref.rows[w].z)) for w in keys(r.rows))
    rms=sqrt(sum(sum(abs2,r.rows[w].z.-ref.rows[w].z) for w in keys(r.rows))/sum(length(r.rows[w].z) for w in keys(r.rows)))
    @printf("COORD_COMPARE %s max|dz| %.3e pu  rms %.3e pu  solver_s mean %.3f  status %s\n",f,e,rms,
        sum(r.rows[w].solver_s for w in keys(r.rows))/length(r.rows),join(unique(r.rows[w].status for w in keys(r.rows)),"/"))
end' 2>&1 | tee -a compare.txt
grep -h "COORD w=\|PROBE t=" coord_*.log stage_*.log | sort | head -80 > detail.txt

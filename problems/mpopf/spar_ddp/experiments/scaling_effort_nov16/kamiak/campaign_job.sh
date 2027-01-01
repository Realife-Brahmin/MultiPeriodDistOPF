#!/usr/bin/env bash
# Two-repeat matched runs on the October 16 campaign's protocol (run_case.sh of
# proper_logging_campaign_oct16) with the current DDP: chunked scan where it is
# shallower, the multiplier-step rule DDP_SPLIT (default 3: the
# multipliers never step further than the controls), balanced
# combinations on the rounds path, collector once a pass. Ipopt as in October:
# HSL MA57/MA97 on one thread, tol 1e-6, monotone, original-residual output.
# Both: periodic profile, per-system C_B and soft terminal SOC, screening
# substation,vupper,ell,psubs, shared load-flow start, full warm-up; original
# primal residual logged for DDP; OpenDSS check after every solve.
# Repeat 1 runs the arms in the given order, repeat 2 in reverse.
# Batteries lose energy, BATTERY_EFFICIENCY each way (default 0.95, the decks' value;
# 1.0 gives the lossless model of the campaigns up to November). The check after
# each solve includes the replay with OpenDSS's own batteries carrying the energy.
# DDP_RIGHT=1: right-sided merge kernel; DDP_LEND=n: up to n BLAS threads a merge, on
# the cores of idle workers (procs_pass.jl); defaults 1 and 8. An arm "ddp-r<0|1>l<n>"
# sets both and an arm "ddp-s<k>" the step rule, to compare them on one node.
# An arm with "-mkl" (ddp-mkl, ma57-mkl, ma97-mkl) does its dense matrix work with Intel MKL
# instead of OpenBLAS: DDP through FILTERDDP_BLAS_LIB, the HSL solvers by preloading it.
# An arm "ddp-umf" or "ddp-umf-mkl" eliminates the network with UMFPACK instead of the feeder
# tree (sparse_network_ablation.jl); its solutions are then compared with those of ddp-mkl.
# "-one" in an arm closes the periods one by one instead of merging them in pairs, "-auto" takes the
# faster of the two (FILTERDDP_PROCS_ONEBYONE in procs_pass.jl); "-b<ms>" is FILTERDDP_PROCS_BLOCKTIME.
# For example ddp-auto-b5-mkl.
# Start, both solvers: power flow with the batteries at BATTERY_START (0.45) of their
# rating both ways, net storage power zero. DDP_START (3): its starting prices and
# battery-bound multipliers (price_start.jl); Ipopt estimates its own.
# Both solvers stop at 1e-6 on every system (until 2026-12-28 DDP at 1e-5 but for ieee123).
# DDP_FINAL (1): DDP stops only after a step at the last barrier value, tolerance / 10. The
# campaign of 2026-12-28 ran without it, and sf7k and sf15k at T=288 stopped one value early.
# DDP_REPS=1 for a diagnostic of the iteration path (default 2, reportable runs).
#   sbatch ... campaign_job.sh <system> "<T list>" "<arms: ddp ma57 ma97>"
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C/repo" || exit 2
SYS=$1; TS=$2; ARMS=$3
# every file the solves and both OpenDSS checks read (the replay's was once left out of the package)
for f in problems/mpopf/tadmm/review_pilot/sequential_dss.jl test_networks/$SYS/Master.dss test_networks/parse_opendss.jl \
         problems/mpopf/spar_ddp/Manifest.toml problems/mpopf/spar_ddp/examples/power_system/opendss_chronological.jl; do
  [ -s "$f" ] || { echo "MISSING_FILE $f"; exit 2; }
done
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH
export JULIA_DEPOT_PATH=/home/aryan.jha/kamiak_jobs/block_value_nov17/julia-depot
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
# every file the deck redirects to, or the OpenDSS checks cannot run (sf15k's first conic runs, December 30)
for f in $(tr -d '\r' < test_networks/$SYS/Master.dss | awk 'tolower($1) == "redirect" {print $2}'); do
  [ -s "test_networks/$SYS/$f" ] || { echo "MISSING_FILE test_networks/$SYS/$f"; exit 2; }
done
unset NO_COLOR FORCE_COLOR OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY LD_PRELOAD
M="$C/jobs/${SLURM_JOB_ID}_$SYS"; mkdir -p "$M"
{ date -Is; hostname; julia --version; lscpu; scontrol show job "$SLURM_JOB_ID"; } > "$M/hardware.txt"
grep -q '6438Y+' "$M/hardware.txt" || { echo "WRONG_NODE"; exit 2; }
echo "DDP_SPLIT=${DDP_SPLIT:-3} DDP_REPS=${DDP_REPS:-2} DDP_RIGHT=${DDP_RIGHT:-1} DDP_LEND=${DDP_LEND:-8} DDP_START=${DDP_START:-3} DDP_FINAL=${DDP_FINAL:-1} BATTERY_START=${BATTERY_START:-0.45} IPOPT_START=${IPOPT_START:-} TOL=1e-6 BATTERY_EFFICIENCY=${BATTERY_EFFICIENCY:-0.95} base_commit=$(cat "$C/base_commit.txt" 2>/dev/null)" > "$M/settings.txt"
squeue -h -w "$SLURMD_NODENAME" -t RUNNING,COMPLETING,SUSPENDED -o '%i %u %C' > "$M/node_jobs.txt"
P=problems/mpopf/spar_ddp; R=$P/results
mkdir -p $R/network_filterddp $R/parallel_in_time/logs $R/opendss_check $R/kkt_ordering/captures/solutions
export REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=1
export BATTERY_EFFICIENCY=${BATTERY_EFFICIENCY:-0.95} BATTERY_START=${BATTERY_START:-0.45}
TOL=1e-6
MKL=/opt/apps/intel/25.0/mkl/2025.0/lib/intel64; IOMP=/opt/apps/intel/25.0/compiler/2025.0/lib
REV=$(echo $ARMS | tr ' ' '\n' | tac | tr '\n' ' ')
for T in $TS; do
  D=$R/network_filterddp/network_data_${SYS}_T${T}_periodic.jls
  if [ ! -s "$D" ]; then
    PROFILE_PERIODIC=1 julia --startup-file=no --project=$P $P/examples/power_system/export_ieee123c_data.jl "$SYS" "$T" > "$M/export_T$T.log" 2>&1 || { echo "EXPORT_FAILED T=$T" >> "$M/summary.txt"; continue; }
  fi
  sha256sum "$D" >> "$M/inputs.sha256"
  W=$(( T < 63 ? T : 63 ))
  for REP in $(seq 1 ${DDP_REPS:-2}); do
    LIST=$ARMS; [ $REP = 2 ] && LIST=$REV
    for A in $LIST; do
      tag=camp_${SLURM_JOB_ID}_${A}_r$REP
      echo "BEGIN T=$T arm=$A repeat=$REP $(date -Is)" >> "$M/summary.txt"; t0=$(date +%s)
      if [ "${A%%-*}" = ddp ]; then
        RIGHT=${DDP_RIGHT:-1}; LEND=${DDP_LEND:-8}; SPLIT=${DDP_SPLIT:-3}
        BL=(); [ "$A" != "${A%-mkl}" ] && BL=(FILTERDDP_BLAS_LIB=$MKL/libmkl_rt.so MKL_THREADING_LAYER=INTEL LD_LIBRARY_PATH=$MKL:$IOMP:${LD_LIBRARY_PATH:-})
        case $A in ddp-umf*) BL+=(FILTERDDP_NETWORK_BACKEND=umfpack);; esac
        ONE=0; case $A in *-one*) ONE=1;; *-auto*) ONE=auto;; esac
        BT=0; case $A in *-b[0-9]*) BT=${A#*-b}; BT=${BT%%-*};; esac
        case $A in ddp-r?l*) RIGHT=${A#ddp-r}; RIGHT=${RIGHT%%l*}; LEND=${A##*l};; ddp-s?) SPLIT=${A#ddp-s};; esac
        FILTERDDP_PROCS_ONEBYONE=$ONE FILTERDDP_PROCS_BLOCKTIME=$BT FILTERDDP_PAIRED_RIGHT=$RIGHT FILTERDDP_PROCS_LEND=$LEND FILTERDDP_PROCS_WORKERS=$W FILTERDDP_PROCS_GC=pass FILTERDDP_PROCS_CHUNKED=1 FILTERDDP_PROCS_BALANCED=1 \
        FILTERDDP_SPLIT_STEP=$SPLIT FILTERDDP_PRICE_START=${DDP_START:-3} FILTERDDP_FINAL_BARRIER=${DDP_FINAL:-1} FILTERDDP_FEASIBILITY_DIAGNOSTIC=1 FILTERDDP_SCREEN_ABLATION_ORIGINAL_BOUNDS=1 \
          PAIRED_WARMUP=full PAIRED_TOL=$TOL env "${BL[@]}" bash $P/examples/power_system/run_paired.sh "$SYS" "$T" procs "$tag" > "$M/run_T${T}_${A}_r$REP.out" 2>&1
        L=$R/parallel_in_time/logs/fddp_${SYS}_T${T}_paired_${tag}.log; O=$R/opendss_check/parsim_${SYS}_T${T}_paired_${tag}.log
        RES="$(grep -E 'solve complete' "$L" | tail -1) | $(grep -oE 'FilterDDP objective=[-0-9.eE+]+ max_equality_residual=[0-9.eE+-]+' "$L") | end $(grep -oE 'outcome=converged.*' "$L" | tail -1 | grep -oE 'mu=[0-9.eE+-]+')"
      else
        PL=(); [ "$A" != "${A%-mkl}" ] && PL=(LD_LIBRARY_PATH=$MKL:${LD_LIBRARY_PATH:-} "LD_PRELOAD=$MKL/libmkl_core.so.2 $MKL/libmkl_sequential.so.2 $MKL/libmkl_gf_lp64.so.2")
        if [ "${A%-mkl}" = ma97 ]; then lib=$HOME/opt/hsl-private/install/hsl_ma97-2.8.1-metis-openmp/lib/libhsl_ma97.so; extra=ma97_order=amd
        else lib=$HOME/opt/hsl-private/install/ma57-3.11.3-metis/lib/libma57.so; extra=ma57_pivot_order=2; fi
        L=$M/ipopt_T${T}_${A}_r$REP.log; SOL=$M/sol_T${T}_${A}_r$REP.jls
        IPOPT_SCREEN=substation,vupper,ell,psubs IPOPT_LOADFLOW_START=1 IPOPT_MATCH_DDP_START=1 IPOPT_TRACE=1 IPOPT_WARMUP=full \
          IPOPT_EXTRA_OPTIONS="linear_solver=${A%-mkl};hsllib=$lib;linear_system_scaling=none;tol=1e-6;mu_strategy=monotone;inf_pr_output=original;$extra${IPOPT_START:+;$IPOPT_START}" \
          IPOPT_SAVE_DISPATCH=$SOL env "${PL[@]}" julia --startup-file=no --project=$P $P/examples/power_system/centralized_ipopt_matched.jl "$SYS" "$T" "$M/ipopt_T${T}_${A}_r${REP}_internal.log" > "$L" 2>&1
        bash $P/examples/power_system/run_opendss_check.sh "$SYS" "$T" "$SOL" "$tag" > "$M/opendss_T${T}_${A}_r$REP.out" 2>&1
        rm -f "$SOL"; O=$R/opendss_check/$tag.log
        RES="$(grep -oE 'status=[A-Z_]+ iterations=[0-9]+ objective=[-0-9.eE+]+ solve_time_s=[0-9.]+' "$L" | head -1)"
      fi
      cp "$L" "$M/" 2>/dev/null; cp "$O" "$M/" 2>/dev/null
      echo "END T=$T arm=$A repeat=$REP wall=$(( $(date +%s) - t0 ))s | $RES | $(grep -oE 'charge_and_discharge_max_kw=[0-9.e+-]+ battery_periods=[0-9]+' "$L") | $(grep -oE 'below limit: [0-9]+ of [0-9]+|above limit: [0-9]+|execution=[a-zA-Z]+' "$O" 2>/dev/null | tr '\n' ' ')$(grep -q OPENDSS_CHRONOLOGICAL "$O" 2>/dev/null || echo NO_REPLAY)" >> "$M/summary.txt"
    done
  done
done
# tree against UMFPACK: same convergence, objective and trajectory (BASE: the first arm with the tree)
BASE=$(echo $ARMS | tr ' ' '\n' | grep '^ddp' | grep -v umf | head -1)
SD=$R/kkt_ordering/captures/solutions
for T in $TS; do for REP in $(seq 1 ${DDP_REPS:-2}); do for A in $ARMS; do
  case $A in ddp-umf*) ;; *) continue;; esac
  a=${SYS}_T${T}_paired_camp_${SLURM_JOB_ID}_${BASE}_r$REP; b=${SYS}_T${T}_paired_camp_${SLURM_JOB_ID}_${A}_r$REP
  julia --startup-file=no --project=$P $P/experiments/tree_ablation/validate_pair.jl $SD/sol_parsim_$a.jls $SD/sol_parsim_$b.jls \
    $R/parallel_in_time/logs/fddp_$a.log $R/parallel_in_time/logs/fddp_$b.log > "$M/pair_T${T}_${A}_r$REP.txt" 2>&1
  echo "PAIR T=$T arm=$A repeat=$REP $(grep -E 'TREE_ABLATION_PAIR_PASS|ERROR' "$M/pair_T${T}_${A}_r$REP.txt" | head -1)" >> "$M/summary.txt"
done; done; done
date -Is > "$M/finished"

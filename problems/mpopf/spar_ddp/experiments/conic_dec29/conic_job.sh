#!/usr/bin/env bash
# Conic solvers on the campaign's exported problems (lossy_campaign_dec28): the same data
# files, prices, C_B, soft terminal SOC, battery efficiency and dropped limits, on the same
# node type. centralized_ipopt_matched.jl states the same model to each solver; each solve
# is followed by both OpenDSS checks, as in campaign_job.sh.
# Arms: <solver>-t<threads>[-e<tolerance>][-x<setting>], settings listed below, solver one of gurobi13, gurobi14, mosek, clarabel;
# the tolerance is 1e-6 unless given (Gurobi's own defaults; MOSEK's own is 1e-8).
# Repeat 1 runs the arms in the given order, repeat 2 in reverse. CONIC_REPS (default 2),
# SOLVE_LIMIT (default 3h, wall time of one solve with its model building).
# ANY_NODE=1 only for a functional check, never for reported times.
#   sbatch ... conic_job.sh <system> "<T list>" "<arms>"
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C/repo" || exit 2
SYS=$1; TS=$2; ARMS=$3
P=problems/mpopf/spar_ddp; R=$P/results
for f in problems/mpopf/tadmm/review_pilot/sequential_dss.jl test_networks/$SYS/Master.dss test_networks/parse_opendss.jl \
         $P/Manifest.toml $P/examples/power_system/opendss_chronological.jl test_networks/LoadShapeDefault.dss \
         test_networks/LoadShapePSubsCostDefault.dss test_networks/LoadShapePVDefault.dss; do
  [ -s "$f" ] || { echo "MISSING_FILE $f"; exit 2; }
done
# every file the deck redirects to, or the OpenDSS checks cannot run (sf15k's first conic runs, December 30)
for f in $(tr -d '\r' < test_networks/$SYS/Master.dss | awk 'tolower($1) == "redirect" {print $2}'); do
  [ -s "test_networks/$SYS/$f" ] || { echo "MISSING_FILE test_networks/$SYS/$f"; exit 2; }
done
unset NO_COLOR FORCE_COLOR OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY LD_PRELOAD
M="$C/jobs/${SLURM_JOB_ID}_$SYS"; mkdir -p "$M" $R/opendss_check $R/network_filterddp
{ date -Is; hostname; lscpu; scontrol show job "$SLURM_JOB_ID"; } > "$M/hardware.txt"
[ "${ANY_NODE:-0}" = 1 ] || grep -q '6438Y+' "$M/hardware.txt" || { echo "WRONG_NODE"; exit 2; }
echo "ARMS=$ARMS CONIC_REPS=${CONIC_REPS:-2} TOL=1e-6 unless in the arm BATTERY_EFFICIENCY=0.95 base_commit=$(cat "$C/base_commit.txt")" > "$M/settings.txt"
squeue -h -w "$SLURMD_NODENAME" -t RUNNING,COMPLETING,SUSPENDED -o '%i %u %C' > "$M/node_jobs.txt"
export REDUCED_PROFILE=periodic REDUCED_CB=system TERMINAL_SOC_SOFT=1 BATTERY_EFFICIENCY=0.95 BATTERY_START=0.45
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1
K=$HOME/kamiak_jobs
CONIC_DEPOT=$K/tadmm_sc_nov24_solvers/julia-depot:$HOME/.julia
for x in tadmm_review_nov11_large10k_interim_ice tadmm_review_nov08_horizon_sweep tadmm_review_nov08_watchdog_rho tadmm_review_nov07_accuracy_fix tadmm_review_nov07_parallel tadmm_review_nov07_v2 tree_ablation_oct20_campaign_v2; do
  CONIC_DEPOT=$CONIC_DEPOT:$K/$x/julia-depot
done
DDP_DEPOT=$K/block_value_nov17/julia-depot
REV=$(echo $ARMS | tr ' ' '\n' | tac | tr '\n' ' ')
for T in $TS; do
  D=$R/network_filterddp/network_data_${SYS}_T${T}_periodic.jls
  [ -s "$D" ] || { echo "MISSING_DATA T=$T" >> "$M/summary.txt"; continue; }
  sha256sum "$D" >> "$M/inputs.sha256"
  for REP in $(seq 1 ${CONIC_REPS:-2}); do
    LIST=$ARMS; [ $REP = 2 ] && LIST=$REV
    for A in $LIST; do
      tag=conic_${SLURM_JOB_ID}_${A}_r$REP; t0=$(date +%s)
      echo "BEGIN T=$T arm=$A repeat=$REP $(date -Is)" >> "$M/summary.txt"
      S=${A%%-*}; TH=${A#*-t}; TH=${TH%%-*}; TOL=1e-6; case $A in *-e*) TOL=${A##*-t$TH-e}; TOL=${TOL%%-x*};; esac
      GOPT=; MOPT=; SCALE=1
      case $A in *-x*) case ${A##*-x} in
        presolve0) GOPT=Presolve=0; MOPT=MSK_IPAR_PRESOLVE_USE=0;;
        presolve1) GOPT=Presolve=1;;
        aggregate0) GOPT=Aggregate=0;;
        scale2) GOPT=ScaleFlag=2;;
        homog) GOPT=BarHomogeneous=1;;
        dual) MOPT=MSK_IPAR_INTPNT_SOLVE_FORM=2;;
        lindep0) MOPT=MSK_IPAR_PRESOLVE_LINDEP_USE=0;;
        objscale) SCALE=0.001; GOPT=ObjScale=1000;;   # MOSEK by the driver, Gurobi by its own option
        numeric1) GOPT=NumericFocus=1;;
        numeric3) GOPT=NumericFocus=3;;
        *) echo "UNKNOWN_SETTING $A" >> "$M/summary.txt"; continue;;
      esac;; esac
      ENVDIR=$C/conic_env; EX=()
      case $S in
        gurobi13) SOLVER=gurobi; EX=(GRB_LICENSE_FILE=/opt/apps/gurobi/13.0.1/licenses/gurobi.lic);;
        gurobi14) SOLVER=gurobi; ENVDIR=$C/conic_env_g14; G=$HOME/opt/gurobi1400/linux64
                  EX=(GUROBI_HOME=$G LD_LIBRARY_PATH=$G/lib:${LD_LIBRARY_PATH:-} GRB_LICENSE_FILE=${G14_LICENSE:-/opt/apps/gurobi/14.0.0/licenses/gurobi.lic});;
        *) SOLVER=$S;;
      esac
      L=$M/conic_T${T}_${A}_r$REP.log; SOL=$M/sol_T${T}_${A}_r$REP.jls
      env "${EX[@]}" JULIA_DEPOT_PATH=$CONIC_DEPOT CENTRAL_SOLVER=$SOLVER CONIC_THREADS=$TH CONIC_TOL=$TOL \
        GUROBI_EXTRA_OPTIONS="$GOPT" MOSEK_EXTRA_OPTIONS="$MOPT" CONIC_OBJ_SCALE=$SCALE \
        IPOPT_SCREEN=substation,vupper,ell,psubs IPOPT_SAVE_DISPATCH=$SOL \
        timeout "${SOLVE_LIMIT:-3h}" "$HOME/opt/julia-1.12.4/bin/julia" --startup-file=no --project="$ENVDIR" \
        $P/examples/power_system/centralized_ipopt_matched.jl "$SYS" "$T" "$M/conic_T${T}_${A}_r${REP}_solver.log" > "$L" 2>&1
      code=$?
      if [ -s "$SOL" ]; then
        PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=$DDP_DEPOT \
          bash $P/examples/power_system/run_opendss_check.sh "$SYS" "$T" "$SOL" "$tag" > "$M/opendss_T${T}_${A}_r$REP.out" 2>&1
        rm -f "$SOL"
      fi
      O=$R/opendss_check/$tag.log; cp "$O" "$M/" 2>/dev/null
      echo "END T=$T arm=$A repeat=$REP exit=$code wall=$(( $(date +%s) - t0 ))s | $(grep -oE 'status=[A-Z_]+ iterations=[0-9-]+ objective=[-0-9.eE+NaN]+ solve_time_s=[0-9.NaN]+' "$L" | head -1) $(grep -oE 'solver=[0-9][0-9.]*|maxrss_mib=[0-9.]+|largest=[-+0-9.e]+' "$L" | tr '\n' ' ') | $(grep -oE 'charge_and_discharge_max_kw=[0-9.e+-]+ battery_periods=[0-9]+' "$L") | $(grep -oE 'below limit: [0-9]+ of [0-9]+|above limit: [0-9]+|execution=[a-zA-Z]+' "$O" 2>/dev/null | tr '\n' ' ')$(grep -q OPENDSS_CHRONOLOGICAL "$O" 2>/dev/null || echo NO_REPLAY)" >> "$M/summary.txt"
    done
  done
done
date -Is > "$M/finished"

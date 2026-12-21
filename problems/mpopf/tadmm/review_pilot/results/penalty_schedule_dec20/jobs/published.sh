#!/bin/bash
set -euo pipefail
export SC_BALANCE=2
export SC_BALANCE_STEP=1.5
export SC_MAX_ITER=1000
export SC_ETA=0.95
export SC_NWORKERS=16
export SC_REFERENCE=2650707.256123662926
export SC_PIN_NET=0
export SC_REFUSE_RHO=4
export SC_REPAIR_LOG=1
export SC_REPAIR_MAX_ITER=3000
export SC_RHO=2:0.0625:20
export SC_SCD_LOSS_ALPHA=0.001
export TADMM_CB_PROFILE=july
export TADMM_LINEAR_SOLVER=ma57
export TADMM_SCREEN=substation,vupper,ell
printf "%s  %s\n" 02d3b377324a7c02314799292fe4393f8ef119c2fe05071acbfc95da7c2616f1 /home/aryan.jha/kamiak_jobs/tadmm-naps-benchmarks-dec13.ukicgmpa/ma57/source/problems/mpopf/spar_ddp/results/network_filterddp/network_data_large10kC_1ph_T96_periodic.jls | sha256sum -c -
exec bash /home/aryan.jha/kamiak_jobs/penalty_schedule_dec20/source/problems/mpopf/tadmm/review_pilot/kamiak_storage_coordinator_lean.sh /home/aryan.jha/kamiak_jobs/penalty_schedule_dec20 large10kC_1ph 96 published

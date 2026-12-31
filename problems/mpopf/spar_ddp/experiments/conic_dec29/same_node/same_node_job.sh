#!/usr/bin/env bash
# DDP and the conic solvers on one node, one after the other: campaign_job.sh of onebyone_dec30/v2, then conic_job_v2.sh
# of conic_dec29, unchanged, inside one allocation. Nodes differ by up to 20%, more than DDP's lead on sf15k at T=24.
#   sbatch ... same_node_job.sh <system> "<T list>" "<DDP arms>" "<conic arms>"
K=$HOME/kamiak_jobs
( export SLURM_SUBMIT_DIR=$K/onebyone_dec30/v2; bash "$SLURM_SUBMIT_DIR/campaign_job.sh" "$1" "$2" "$3" )
( export SLURM_SUBMIT_DIR=$K/conic_dec29; bash "$SLURM_SUBMIT_DIR/conic_job_v2.sh" "$1" "$2" "$4" )

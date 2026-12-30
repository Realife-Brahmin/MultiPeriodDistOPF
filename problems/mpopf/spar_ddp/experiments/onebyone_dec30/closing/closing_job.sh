#!/usr/bin/env bash
#   sbatch -A dubey -p kamiak -N1 -n1 -c64 --mem=60G -t 25:00 -C "sapphirerapids&cores-64" closing_job.sh
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C" || exit 2
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=$HOME/kamiak_jobs/block_value_nov17/julia-depot JULIA_NUM_THREADS=1
unset LD_PRELOAD OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY
M=$C/jobs/${SLURM_JOB_ID}_closing; mkdir -p "$M"; { date -Is; hostname; lscpu; numactl -H; } > "$M/hardware.txt" 2>&1
MKL=/opt/apps/intel/25.0/mkl/2025.0/lib/intel64; IOMP=/opt/apps/intel/25.0/compiler/2025.0/lib
export MKL_THREADING_LAYER=INTEL CPU_BLAS_LIB=$MKL/libmkl_rt.so LD_LIBRARY_PATH=$MKL:$IOMP:${LD_LIBRARY_PATH:-} OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
r() { env "${@:3}" SIZE=$1 CPU_THREADS=$2 julia --startup-file=no closing_bench.jl >> "$M/closing.txt" 2>&1; }
for th in 8 16 25 32 48 64; do r 1496 $th KMP_BLOCKTIME=0; done
for th in 16 32 64; do r 1496 $th KMP_BLOCKTIME=5; done
for th in 16 32 64; do r 1496 $th KMP_BLOCKTIME=5 KMP_AFFINITY=granularity=fine,compact; done
for th in 32 64; do r 1496 $th KMP_BLOCKTIME=5 KMP_AFFINITY=granularity=fine,scatter; done
for th in 8 16 32 64; do r 1020 $th KMP_BLOCKTIME=5; done
for th in 8 16 32; do r 506 $th KMP_BLOCKTIME=5; done
date -Is > "$M/finished"

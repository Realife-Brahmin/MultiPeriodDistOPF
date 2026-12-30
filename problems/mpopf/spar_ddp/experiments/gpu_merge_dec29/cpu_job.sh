#!/usr/bin/env bash
# The closing and the merge on 8, 16 and 32 cores of a campaign-type node (one socket has 32).
#   sbatch -A dubey -p kamiak -N1 -n1 -c32 --mem=48G -t 20:00 -C "sapphirerapids&cores-64" cpu_job.sh
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C" || exit 2
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=$C/julia-depot JULIA_NUM_THREADS=1
unset LD_PRELOAD OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY
M=$C/jobs/${SLURM_JOB_ID}_cpu; mkdir -p "$M"; { date -Is; hostname; lscpu; taskset -cp $$; } > "$M/hardware.txt"
MKL=/opt/apps/intel/25.0/mkl/2025.0/lib/intel64; IOMP=/opt/apps/intel/25.0/compiler/2025.0/lib
for t in 8 16 32; do
  CPU_THREADS=$t MKL_NUM_THREADS=$t OMP_NUM_THREADS=$t MKL_DYNAMIC=FALSE MKL_THREADING_LAYER=INTEL CPU_BLAS_LIB=$MKL/libmkl_rt.so LD_LIBRARY_PATH=$MKL:$IOMP:${LD_LIBRARY_PATH:-} julia --startup-file=no merge_cpu.jl >> "$M/cpu.txt" 2>&1
  CPU_THREADS=$t OPENBLAS_NUM_THREADS=$t julia --startup-file=no merge_cpu.jl >> "$M/cpu.txt" 2>&1
done; date -Is > "$M/finished"

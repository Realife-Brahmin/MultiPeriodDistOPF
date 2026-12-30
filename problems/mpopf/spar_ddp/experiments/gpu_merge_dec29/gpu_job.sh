#!/usr/bin/env bash
# One merge on an H100 against the campaign's kernel on 1 and 8 cores of the same node.
#   sbatch -A dubey -p kamiak -N1 -n1 -c8 --mem=48G -t 40:00 --gres=gpu:tesla:1 -C h100 gpu_job.sh
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C" || exit 2; [ -e setup_done ] || { echo NO_SETUP; exit 2; }
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=$C/julia-depot JULIA_NUM_THREADS=1
unset NO_COLOR FORCE_COLOR LD_PRELOAD OMP_PROC_BIND OMP_PLACES GOMP_CPU_AFFINITY KMP_AFFINITY
M=$C/jobs/${SLURM_JOB_ID}_${SLURM_RESTART_COUNT:-0}; mkdir -p "$M"
{ date -Is; hostname; lscpu; nvidia-smi; nvidia-smi --query-gpu=name,driver_version,pcie.link.gen.max,pcie.link.width.max,memory.total --format=csv; squeue -h -w "$SLURMD_NODENAME" -o '%i %C %b'; } > "$M/hardware.txt" 2>&1
OPENBLAS_NUM_THREADS=8 julia --startup-file=no --project=env merge_bench.jl > "$M/gpu.txt" 2>&1; echo "gpu exit $?" >> "$M/summary.txt"
MKL=/opt/apps/intel/25.0/mkl/2025.0/lib/intel64; IOMP=/opt/apps/intel/25.0/compiler/2025.0/lib
for t in 1 8; do
  CPU_THREADS=$t OPENBLAS_NUM_THREADS=$t julia --startup-file=no merge_cpu.jl >> "$M/cpu.txt" 2>&1
  CPU_THREADS=$t MKL_NUM_THREADS=$t OMP_NUM_THREADS=$t MKL_THREADING_LAYER=INTEL CPU_BLAS_LIB=$MKL/libmkl_rt.so LD_LIBRARY_PATH=$MKL:$IOMP:${LD_LIBRARY_PATH:-} julia --startup-file=no merge_cpu.jl >> "$M/cpu.txt" 2>&1
done
echo "cpu lines $(grep -c '^CPU' "$M/cpu.txt")" >> "$M/summary.txt"; date -Is > "$M/finished"

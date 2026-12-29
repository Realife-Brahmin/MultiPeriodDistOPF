#!/usr/bin/env bash
source /etc/profile 2>/dev/null; module load intel/25.0 2>&1
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=/home/aryan.jha/kamiak_jobs/block_value_nov17/julia-depot JULIA_NUM_THREADS=1
unset OMP_NUM_THREADS MKL_NUM_THREADS
MKL=$(ls ${MKLROOT:-/nope}/lib/libmkl_rt.so* ${MKLROOT:-/nope}/lib/intel64/libmkl_rt.so* 2>/dev/null | head -1); echo "MKLROOT=${MKLROOT:-} lib=$MKL"; [ -n "$MKL" ] || exit 3
export MKL_THREADING_LAYER=${MKL_THREADING_LAYER:-INTEL}
julia --startup-file=no merge_blas.jl "$MKL" 1 8

#!/usr/bin/env bash
# CUDA.jl and NVIDIA's libraries into this folder's own Julia depot, on a node without a GPU.
# The toolkit is pinned (12.6 runs on any 525 or later driver) because a shared depot
# otherwise remembers the choice made here, where there is no driver.
set -uo pipefail
C=$SLURM_SUBMIT_DIR; cd "$C" || exit 2
export PATH=$HOME/opt/julia-1.12.7/bin:$PATH JULIA_DEPOT_PATH=$C/julia-depot JULIA_NUM_PRECOMPILE_TASKS=${SLURM_CPUS_PER_TASK:-4}
mkdir -p env; { date -Is; hostname; julia --version; } 
julia --startup-file=no --project=env -e 'using Pkg; Pkg.add("CUDA")' || exit 3
julia --startup-file=no --project=env -e 'using CUDA; CUDA.set_runtime_version!(v"12.6")' || exit 4
julia --startup-file=no --project=env -e 'using CUDA; println("CUDA.jl ", pkgversion(CUDA)); for s in (:CUBLAS, :cuBLAS, :CUSOLVER, :cuSOLVER, :pin, :synchronize); println(s, " ", isdefined(CUDA, s)); end
  B = isdefined(CUDA, :CUBLAS) ? CUDA.CUBLAS : CUDA.cuBLAS; S = isdefined(CUDA, :CUSOLVER) ? CUDA.CUSOLVER : CUDA.cuSOLVER
  for f in (:trsm!, :trsv!, :syrk!, :gemm!, :gemv!); println(f, " ", isdefined(B, f)); end; println("potrf! ", isdefined(S, :potrf!)); show(stdout, "text/plain", methods(CUDA.pin)); println()' || exit 5
cat env/LocalPreferences.toml; du -sh julia-depot; date -Is; touch setup_done

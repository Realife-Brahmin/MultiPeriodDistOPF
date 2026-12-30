# The driver with every period in a process of its own (procs_pass.jl).
# Usage: as ieee123c_filterddp.jl. FILTERDDP_PROCS_WORKERS: the number of worker
# processes (default: one per period); each runs one Julia thread and one BLAS
# thread. The coordinator is one more process.
# FILTERDDP_BLAS_LIB: path of an MKL libmkl_rt.so, used for all dense matrix work in
# place of Julia's OpenBLAS (default: OpenBLAS). KMP_BLOCKTIME=0 is OPENBLAS_THREAD_TIMEOUT's
# counterpart: lent threads sleep as soon as their merge ends. FILTERDDP_PROCS_BLOCKTIME=ms keeps
# both libraries' threads awake that long between calls (default 0): with 0 ms a closing of
# 1,496 batteries on 32 threads takes 15 ms, with 5 ms 11 ms.
using Distributed
const PS = @__DIR__
const PROCS_DRIVER = joinpath(PS, "ieee123c_filterddp.jl")
const PROCS_PASS = joinpath(PS, "procs_pass.jl")
let T = parse(Int, ARGS[2])
    W = min(T, parse(Int, get(ENV, "FILTERDDP_PROCS_WORKERS", string(T))))
    awake = parse(Int, get(ENV, "FILTERDDP_PROCS_BLOCKTIME", "0"))
    t0 = time()
    addprocs(W; exeflags=`--startup-file=no --project=$(Base.active_project()) --threads=1`,
             # OPENBLAS_THREAD_TIMEOUT: threads lent to a merge (FILTERDDP_PROCS_LEND) stop
             # spinning after 2^18 cycles, about 0.1 ms, instead of 30 ms into the next step.
             env=["OPENBLAS_NUM_THREADS" => "1", "JULIA_NUM_THREADS" => "1", "OPENBLAS_THREAD_TIMEOUT" => string(awake == 0 ? 18 : 21 + ceil(Int, log2(awake))), "KMP_BLOCKTIME" => string(awake)])
    println("PROCS workers started: ", W, " in ", round(time() - t0; digits=1), " s")
end
@everywhere using LinearAlgebra
@everywhere let lib = get(ENV, "FILTERDDP_BLAS_LIB", "")
    if !isempty(lib)
        BLAS.lbt_forward(lib; clear=true, suffix_hint="64"); BLAS.lbt_forward(lib; suffix_hint="")
        BLAS.set_num_threads(1)
    end
end
println("PROCS_BLAS ", join(unique(basename(l.libname) for p in procs() for l in remotecall_fetch(() -> BLAS.get_config().loaded_libs, p)), " "))
@everywhere begin
    include($PROCS_DRIVER)                # defines main(); does not run it
    include($PROCS_PASS)
end
let system = ARGS[1], T = parse(Int, ARGS[2])
    ptag = haskey(ENV, "REDUCED_PROFILE") ? "_" * ENV["REDUCED_PROFILE"] : ""
    data = deserialize(joinpath(REPO, "problems", "mpopf", "spar_ddp", "results", "network_filterddp", "network_data_$(system)_T$(T)$(ptag).jls"))
    procs_install(system, T, length(data[:Bset]); data=data)
end
main()
rmprocs(workers())

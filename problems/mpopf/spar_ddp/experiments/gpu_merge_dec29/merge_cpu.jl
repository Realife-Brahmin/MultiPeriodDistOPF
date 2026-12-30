# The same merge and closing on the CPU with the campaign's own kernel (paired_pass.jl), at the
# thread count of OPENBLAS_NUM_THREADS / MKL_NUM_THREADS. CPU_BLAS_LIB=path loads MKL.
using LinearAlgebra, Printf, Statistics
include(joinpath(@__DIR__, "elements.jl"))
if haskey(ENV, "CPU_BLAS_LIB")                # as procs_main.jl loads it
    BLAS.lbt_forward(ENV["CPU_BLAS_LIB"]; clear=true, suffix_hint="64"); BLAS.lbt_forward(ENV["CPU_BLAS_LIB"]; suffix_hint="")
end
println("CPU_BLAS ", join(unique(basename(l.libname) for l in BLAS.get_config().loaded_libs), " "))
nt = parse(Int, ENV["CPU_THREADS"]); BLAS.set_num_threads(nt)
sym!(A) = LinearAlgebra.copytri!(A, 'U')
function merge!(x, y, w)
    w.K .= x.Mbb .+ y.Maa; w.g .= x.mb .+ y.ma; U = cholesky!(Symmetric(w.K)).U
    copyto!(w.Y1, x.Mab); BLAS.trsm!('R', 'U', 'N', 'N', 1.0, U.data, w.Y1); copyto!(w.Y2, y.Mab); ldiv!(U', w.Y2); ldiv!(U', w.g)
    BLAS.syrk!('U', 'N', -1.0, w.Y1, 1.0, x.Maa); sym!(x.Maa); copyto!(x.Mbb, y.Mbb); BLAS.syrk!('U', 'T', -1.0, w.Y2, 1.0, x.Mbb); sym!(x.Mbb)
    mul!(x.Mab, w.Y1, w.Y2, -1.0, 0.0); mul!(x.ma, w.Y1, w.g, -1.0, 1.0); copyto!(x.mb, y.mb); mul!(x.mb, w.Y2', w.g, -1.0, 1.0)
end
function close!(x, y, w)
    w.K .= x.Mbb .+ y.Maa; w.g .= x.mb .+ y.ma; U = cholesky!(Symmetric(w.K)).U
    copyto!(w.Y1, x.Mab); BLAS.trsm!('R', 'U', 'N', 'N', 1.0, U.data, w.Y1); ldiv!(U', w.g)
    BLAS.syrk!('U', 'N', -1.0, w.Y1, 1.0, x.Maa); sym!(x.Maa); mul!(x.ma, w.Y1, w.g, -1.0, 1.0)
end
lib = haskey(ENV, "CPU_BLAS_LIB") ? "mkl" : "openblas"
for n in parse.(Int, split(get(ENV, "SIZES", "506 1020 1496")))
    a = test_elem(n, 1); y = test_elem(n, 2); x = deepcopy(a); w = (K=zeros(n, n), Y1=zeros(n, n), Y2=zeros(n, n), g=zeros(n))
    for (what, f!) in (("merge", merge!), ("close", close!))
        s = Float64[]
        for k in 1:9
            for q in fieldnames(Elem); copyto!(getfield(x, q), getfield(a, q)); end
            t = @elapsed f!(x, y, w); k > 2 && push!(s, t)
        end
        @printf("CPU n=%d %s lib=%s threads=%d median_ms=%.3f min_ms=%.3f max_ms=%.3f\n", n, what, lib, nt, 1e3median(s), 1e3minimum(s), 1e3maximum(s)); flush(stdout)
    end
end

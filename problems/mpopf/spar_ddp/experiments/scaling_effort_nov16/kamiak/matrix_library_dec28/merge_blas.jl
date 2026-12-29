# The dense work of one battery merge of the pairwise sweep (paired_pass.jl, right-sided kernel) with Julia's
# OpenBLAS and with Intel MKL, same matrices, same process. Args: path of libmkl_rt.so, then thread counts.
using LinearAlgebra, Printf, Random, Statistics
function merge!(K, A1, A2, S1, S2, G, Y1, Y2, M)
    C = cholesky!(Symmetric(copyto!(K, M)); check = false); U = C.U
    copyto!(Y1, A1); BLAS.trsm!('R', 'U', 'N', 'N', 1.0, U.data, Y1)
    copyto!(Y2, A2); ldiv!(U', Y2)
    BLAS.syrk!('U', 'N', -1.0, Y1, 1.0, S1); BLAS.syrk!('U', 'T', -1.0, Y2, 1.0, S2)
    mul!(G, Y1, Y2, -1.0, 0.0)
    return nothing
end
function setup(n)
    rng = MersenneTwister(1); B = randn(rng, n, n); M = B'B / n + I
    return (Matrix(M), randn(rng, n, n) ./ n, randn(rng, n, n) ./ n)
end
function timed(n, reps)
    M, A1, A2 = setup(n); K, S1, S2, G, Y1, Y2 = (zeros(n, n) for _ in 1:6)
    merge!(K, A1, A2, S1, S2, G, Y1, Y2, M); fill!(S1, 0); fill!(S2, 0)
    t = [(@elapsed merge!(K, A1, A2, S1, S2, G, Y1, Y2, M)) for _ in 1:reps]
    return median(t), G
end
function sweep(label, threads)
    out = Dict()
    for n in (249, 270, 506, 1020, 1496), th in threads
        BLAS.set_num_threads(th); t, G = timed(n, n > 1000 ? 9 : 25); out[(n, th)] = (t, copy(G))
        @printf("%-9s n=%4d threads=%d  %.2f ms\n", label, n, th, 1e3t); flush(stdout)
    end
    return out
end
threads = parse.(Int, ARGS[2:end])
println(Sys.cpu_info()[1].model); println(BLAS.get_config())
a = sweep("OpenBLAS", threads)
BLAS.lbt_forward(ARGS[1]; clear = true, suffix_hint = "64"); BLAS.lbt_forward(ARGS[1]; suffix_hint = "")
println(BLAS.get_config())
b = sweep("MKL", threads); a2 = nothing
println("\nbatteries threads OpenBLAS_ms MKL_ms OpenBLAS/MKL largest_difference")
for k in sort(collect(keys(a)))
    @printf("%4d %d %.2f %.2f %.2f %.1e\n", k..., 1e3a[k][1], 1e3b[k][1], a[k][1] / b[k][1], maximum(abs, a[k][2] - b[k][2]))
end

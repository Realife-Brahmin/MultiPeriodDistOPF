# Where the time of closing T periods one by one goes (procs_pass.jl, _pp_close_upper!), on T
# separate slots as in the solve. sum=serial: the present K = Mbb + V loop; sum=blas: threaded copy and axpy.
using LinearAlgebra, Printf, Random
include(joinpath(@__DIR__, "..", "..", "gpu_merge_dec29", "elements.jl"))
if haskey(ENV, "CPU_BLAS_LIB")
    BLAS.lbt_forward(ENV["CPU_BLAS_LIB"]; clear=true, suffix_hint="64"); BLAS.lbt_forward(ENV["CPU_BLAS_LIB"]; suffix_hint="")
end
nt = parse(Int, ENV["CPU_THREADS"]); n = parse(Int, ENV["SIZE"]); T = parse(Int, get(ENV, "T", "24"))
BLAS.set_num_threads(nt)
a = test_elem(n, 1)
slots = [deepcopy(a) for _ in 1:T]
K = zeros(n, n); g = zeros(n)
reset!() = for s in slots, q in fieldnames(Elem); copyto!(getfield(s, q), getfield(a, q)); end
function pass!(slots, K, g, blas, p)
    n = length(g); V = zeros(n, n); v = zeros(n)
    for x in Iterators.reverse(slots)
        t0 = time_ns()
        if blas
            BLAS.blascopy!(n * n, x.Mbb, 1, K, 1); BLAS.axpy!(n * n, 1.0, V, 1, K, 1)
        else
            Mbb = x.Mbb
            @inbounds for j in 1:n; @simd for i in 1:j; K[i, j] = Mbb[i, j] + V[i, j]; end; end
        end
        g .= x.mb .+ v; t1 = time_ns()
        LAPACK.potrf!('U', K); t2 = time_ns()
        BLAS.trsm!('R', 'U', 'N', 'N', 1.0, K, x.Mab); t3 = time_ns()
        BLAS.trsv!('U', 'T', 'N', K, g); BLAS.gemv!('N', -1.0, x.Mab, g, 1.0, x.ma); t4 = time_ns()
        BLAS.syrk!('U', 'N', -1.0, x.Mab, 1.0, x.Maa); t5 = time_ns()
        V = x.Maa; v = x.ma
        p .+= (t1 - t0, t2 - t1, t3 - t2, t4 - t3, t5 - t4)
    end
end
for blas in (false, true)
    R = 4; all = zeros(5)
    for r in 0:R
        reset!(); p = zeros(5); pass!(slots, K, g, blas, p); r > 0 && (all .+= p)
    end
    q = all ./ (R * T * 1e6)
    @printf("CLOSE n=%d threads=%d blocktime=%s affinity=%s sum=%s per_closing_ms total=%.2f sum=%.2f potrf=%.2f trsm=%.2f vectors=%.2f syrk=%.2f\n",
            n, nt, get(ENV, "KMP_BLOCKTIME", "-"), get(ENV, "KMP_AFFINITY", "-"), blas ? "blas" : "serial", sum(q), q...); flush(stdout)
end

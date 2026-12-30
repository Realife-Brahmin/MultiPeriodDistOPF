# One merge on a GPU: the right-sided kernel of paired_pass.jl (_pp_combine_right!), its
# one-sided form (closing a time-step on the known future value), and a whole backward pass of
# T closings with every time-step's matrices sent over and every value sent back.
# Only upper triangles of the symmetric blocks are kept up to date, all that the kernel reads.
using CUDA, Printf, Statistics
include(joinpath(@__DIR__, "elements.jl"))
const BL = isdefined(CUDA, :cuBLAS) ? CUDA.cuBLAS : CUDA.CUBLAS      # the new name first: the old one may warn
const SO = isdefined(CUDA, :cuSOLVER) ? CUDA.cuSOLVER : CUDA.CUSOLVER
dev(e) = Elem(CuArray(e.Maa), CuArray(e.Mab), CuArray(e.Mbb), CuArray(e.ma), CuArray(e.mb))
fields(e) = (e.Maa, e.Mab, e.Mbb, e.ma, e.mb)
send!(d, h) = foreach(copyto!, fields(d), fields(h))
function factor!(K, g, Mbb, mb, Maa, ma)
    K .= Mbb .+ Maa; g .= mb .+ ma
    _, info = SO.potrf!('U', K); info == 0 || error("Cholesky failed: $info")
end
function merge!(x, y, w)
    factor!(w.K, w.g, x.Mbb, x.mb, y.Maa, y.ma)
    copyto!(w.Y1, x.Mab); BL.trsm!('R', 'U', 'N', 'N', 1.0, w.K, w.Y1)
    copyto!(w.Y2, y.Mab); BL.trsm!('L', 'U', 'T', 'N', 1.0, w.K, w.Y2)
    BL.trsv!('U', 'T', 'N', w.K, w.g)
    BL.syrk!('U', 'N', -1.0, w.Y1, 1.0, x.Maa)
    copyto!(x.Mbb, y.Mbb); BL.syrk!('U', 'T', -1.0, w.Y2, 1.0, x.Mbb)
    BL.gemm!('N', 'N', -1.0, w.Y1, w.Y2, 0.0, x.Mab)
    BL.gemv!('N', -1.0, w.Y1, w.g, 1.0, x.ma)
    copyto!(x.mb, y.mb); BL.gemv!('T', -1.0, w.Y2, w.g, 1.0, x.mb)
end
function close!(x, V, v, w)          # value before the time-step, left in x.Maa, x.ma
    factor!(w.K, w.g, x.Mbb, x.mb, V, v)
    BL.trsm!('R', 'U', 'N', 'N', 1.0, w.K, x.Mab)
    BL.trsv!('U', 'T', 'N', w.K, w.g)
    BL.syrk!('U', 'N', -1.0, x.Mab, 1.0, x.Maa)
    BL.gemv!('N', -1.0, x.Mab, w.g, 1.0, x.ma)
end
function cpu_merge(x, y)
    U = cholesky(Symmetric(x.Mbb + y.Maa)).U; Y1 = x.Mab / U; Y2 = U' \ y.Mab; g = U' \ (x.mb + y.ma)
    Elem(x.Maa - Y1 * Y1', -Y1 * Y2, y.Mbb - Y2'Y2, x.ma - Y1 * g, y.mb - Y2'g)
end
# seven timed runs after one to compile and one to settle; reset! is outside the clock
function clock(f!, reset!; reps=7)
    s = Float64[]
    for k in 1:reps+2
        reset!(); CUDA.synchronize()
        t = @elapsed (f!(); CUDA.synchronize()); k > 2 && push!(s, t)
    end
    return s
end
report(n, what, s) = (@printf("GPU n=%d %s median_ms=%.3f min_ms=%.3f max_ms=%.3f\n", n, what, 1e3median(s), 1e3minimum(s), 1e3maximum(s)); flush(stdout))

CUDA.functional(true); CUDA.versioninfo(); println()
for n in parse.(Int, split(get(ENV, "SIZES", "506 1020 1496")))
    hs = [test_elem(n, k) for k in 1:4]                       # host operands, pinned
    foreach(h -> foreach(CUDA.pin, fields(h)), hs)
    out = Elem(zeros(n, n), zeros(n, n), zeros(n, n), zeros(n), zeros(n)); foreach(CUDA.pin, fields(out))
    x = dev(hs[1]); y = dev(hs[2]); w = (K=similar(x.Maa), Y1=similar(x.Maa), Y2=similar(x.Maa), g=similar(x.ma))
    # right answer?
    merge!(x, y, w); r = cpu_merge(hs[1], hs[2]); up(A) = UpperTriangular(Array(A))
    e = maximum((norm(up(x.Maa) - up(r.Maa)) / norm(up(r.Maa)), norm(Array(x.Mab) - r.Mab) / norm(r.Mab),
                 norm(up(x.Mbb) - up(r.Mbb)) / norm(up(r.Mbb)), norm(Array(x.ma) - r.ma) / norm(r.ma), norm(Array(x.mb) - r.mb) / norm(r.mb)))
    @printf("CHECK n=%d merge_relative_difference=%.2e %s\n", n, e, e < 1e-10 ? "PASS" : "FAIL")
    report(n, "merge", clock(() -> merge!(x, y, w), () -> send!(x, hs[1])))
    report(n, "merge_with_transfers", clock(() -> (send!(x, hs[1]); send!(y, hs[2]); merge!(x, y, w); send!(out, x)), () -> nothing))
    report(n, "cholesky_only", clock(() -> SO.potrf!('U', w.K), () -> (w.K .= x.Mbb; send!(x, hs[1]); w.K .= x.Mbb)))
    report(n, "send_one_matrix", clock(() -> copyto!(x.Maa, hs[1].Maa), () -> nothing))
    report(n, "fetch_one_matrix", clock(() -> copyto!(out.Maa, x.Maa), () -> nothing))
    # whole pass, T closings from the last time-step back; the four host operands are reused in turn
    for T in (24, 96, 288)
        V = CUDA.zeros(Float64, n, n); v = CUDA.zeros(Float64, n); final = CuArray(Matrix(1.0I, n, n))
        pass!(moves) = for t in T:-1:1
            moves && send!(x, hs[mod1(t, 4)])
            moves || foreach(copyto!, fields(x), fields(ds[mod1(t, 4)]))
            close!(x, V, v, w); copyto!(V, x.Maa); copyto!(v, x.ma)
            moves && (copyto!(out.Maa, x.Maa); copyto!(out.ma, x.ma))
        end
        ds = map(dev, hs); start!() = (copyto!(V, final); fill!(v, 0.0))
        report(n, "pass_T$(T)_data_on_gpu", clock(() -> pass!(false), start!; reps=3))
        report(n, "pass_T$(T)_with_transfers", clock(() -> pass!(true), start!; reps=3))
        # the same recursion on the CPU, once, as a check of the last value
        if T == 24
            W = Matrix(1.0I, n, n); u = zeros(n)
            for t in T:-1:1
                h = hs[mod1(t, 4)]; U = cholesky(Symmetric(h.Mbb + W)).U; Y = h.Mab / U; g = U' \ (h.mb + u)
                W = h.Maa - Y * Y'; u = h.ma - Y * g
            end
            e = max(norm(UpperTriangular(out.Maa) - UpperTriangular(W)) / norm(UpperTriangular(W)), norm(out.ma - u) / norm(u))
            @printf("CHECK n=%d pass_relative_difference=%.2e %s\n", n, e, e < 1e-10 ? "PASS" : "FAIL")
        end
    end
end
println("BENCH_DONE")

# Without a GPU: does merge_bench.jl parse, and does every GPU call in it match a method?
src = read(joinpath(@__DIR__, "merge_bench.jl"), String)
Meta.parseall(src; filename="merge_bench.jl").args |> x -> any(a -> a isa Expr && a.head in (:error, :incomplete), x) && error("does not parse")
defs = split(src, "CUDA.functional(true)")[1]
include_string(Main, replace(defs, "@__DIR__" => repr(@__DIR__)))
Mt = CuArray{Float64,2,CUDA.DeviceMemory}; Vt = CuArray{Float64,1,CUDA.DeviceMemory}; C = Char; F = Float64
ok = true
for (name, f, sig) in (("potrf!", SO.potrf!, (C, Mt)), ("trsm!", BL.trsm!, (C, C, C, C, F, Mt, Mt)), ("trsv!", BL.trsv!, (C, C, C, Mt, Vt)),
        ("syrk!", BL.syrk!, (C, C, F, Mt, F, Mt)), ("gemm!", BL.gemm!, (C, C, F, Mt, Mt, F, Mt)), ("gemv!", BL.gemv!, (C, F, Mt, Vt, F, Vt)),
        ("copyto! to gpu", copyto!, (Mt, Matrix{F})), ("copyto! to host", copyto!, (Matrix{F}, Mt)), ("pin", CUDA.pin, (Matrix{F},)))
    h = hasmethod(f, Tuple{sig...}); global ok &= h; println(rpad(name, 18), h ? "ok" : "NO METHOD")
end
E = Elem{Mt,Vt}; W = @NamedTuple{K::Mt, Y1::Mt, Y2::Mt, g::Vt}
for (name, f, sig) in (("merge!", merge!, Tuple{E,E,W}), ("close!", close!, Tuple{E,Mt,Vt,W}))
    r = Base.infer_return_type(f, sig); global ok &= r !== Union{}; println(rpad(name, 18), "returns ", r)
end
println("potrf! returns ", Base.infer_return_type(SO.potrf!, Tuple{C,Mt})); println("functional here: ", CUDA.functional())
println(ok ? "CALLS_OK" : "CALLS_FAIL")

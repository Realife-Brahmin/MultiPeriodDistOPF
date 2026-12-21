# Compares the battery powers saved by stage_noise_probe.jl against a reference variant.
# usage: julia stage_noise_compare.jl ref.jls variant.jls [variant.jls ...]
using Serialization, Printf
ref=deserialize(ARGS[1]); base=ref.base
for f in ARGS[2:end]
    r=deserialize(f); errs=Float64[]; solver=Float64[]; wall=Float64[]; its=Int[]; bad=String[]
    for (k,row) in r.rows
        haskey(ref.rows,k) || continue
        push!(errs,maximum(abs.(row.pb .- ref.rows[k].pb))*base)
        push!(solver,row.solver_s); push!(wall,row.wall); push!(its,row.iterations)
        row.status=="OPTIMAL" || push!(bad,"t=$(k[1]) rho=$(k[2]) $(row.status)")
    end
    @printf("COMPARE %-28s max|dpb| %.3e kW  median %.3e kW  solver_s mean %.2f  wall_s mean %.2f  iterations %d-%d  not_optimal %d\n",
        basename(f),maximum(errs),sort(errs)[cld(length(errs),2)],sum(solver)/length(solver),sum(wall)/length(wall),minimum(its),maximum(its),length(bad))
    isempty(bad) || println("  ",join(bad,"; "))
end

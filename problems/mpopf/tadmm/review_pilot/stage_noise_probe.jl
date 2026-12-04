# How accurately one tADMM period solve returns the battery powers, for the current conic stage
# settings (CONIC_TOL, SC_CONIC_OBJ_SHIFT, SC_CONIC_OBJ_SCALE, SC_CONIC_PB_EPI in the environment).
# ADMM cannot converge below the noise in these powers, so this is the first thing to measure
# when a conic stage solver stalls.
# usage: RP=<review_pilot> julia --project=<conic_env> stage_noise_probe.jl instance.jls snapshot.jls
#        t1,t2,... rho1,rho2,... out.jls
# Each (period, rho) is solved twice on the same model: the first absorbs compilation, the second
# is timed (wall includes setting the objective, i.e. any bridging).
include(joinpath(ENV["RP"],"storage_coordinator_actor.jl"))
using Serialization, Printf
d=deserialize(ARGS[1]); snap=deserialize(ARGS[2])
periods=unique(parse.(Int,split(ARGS[3],","))); rhos=parse.(Float64,split(ARGS[4],","))
base=d[:kVA_B]; nb=length(d[:Bset])
z=snap[:z]; u=haskey(snap,:u) ? snap[:u] : zeros(size(z))
println("PROBE_SNAPSHOT keys=",collect(keys(snap))," u_from_snapshot=",haskey(snap,:u))
iters(m)=try MOI.get(m,MOI.BarrierIterations()) catch; -1 end
rows=Dict{Tuple{Int,Float64},Any}()
for t in periods, rho in rhos
    s=make_power_stage_conic(d,t;rho)
    pb=Float64[]; wall=0.0; solver_s=0.0
    for rep in 1:2
        tick=time_ns(); pb,solver_s,_=power_stage_step_conic!(s,d,z[:,t],u[:,t],rho); wall=(time_ns()-tick)/1e9
    end
    st=string(termination_status(s.m)); it=iters(s.m)
    rows[(t,rho)]=(;pb,status=st,iterations=it,solver_s,wall)
    @printf("PROBE t=%d rho=%.1f status=%s iterations=%d solver_s=%.3f wall_s=%.3f sum_pb_kW=%.6f\n",
        t,rho,st,it,solver_s,wall,sum(pb)*base)
    flush(stdout)
end
serialize(ARGS[5],(;env=Dict(k=>get(ENV,k,"") for k in ("CONIC_TOL","SC_CONIC_OBJ_SHIFT","SC_CONIC_OBJ_SCALE","SC_CONIC_PB_EPI")),rows,base))

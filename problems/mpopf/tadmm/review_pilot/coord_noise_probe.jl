# How accurately the conic battery step returns z, at the tolerance in CONIC_TOL: the step of a few
# worker chunks (batteries w:W:nb, as the lean driver splits them) for the target x + u of a saved
# repair snapshot. Compare runs at several tolerances with stage_noise_compare.jl-style output below.
# usage: RP=<review_pilot> julia --project=<conic_env> coord_noise_probe.jl instance.jls snapshot.jls W w1,w2,... out.jls
include(joinpath(ENV["RP"],"storage_coordinator_actor.jl"))
using Serialization, Printf
d=deserialize(ARGS[1]); snap=deserialize(ARGS[2]); W=parse(Int,ARGS[3]); ws=parse.(Int,split(ARGS[4],","))
nb=length(d[:Bset]); target=snap[:x].+snap[:u]
rows=Dict{Int,Any}()
for w in ws
    idx=collect(w:W:nb); c=make_coordinator_conic(d;idx)
    z=zeros(0,0); solver_s=0.0; wall=0.0; st=""
    for rep in 1:2
        tick=time_ns(); row=coordinator_step_conic!(c,d,idx,target[idx,:]); wall=(time_ns()-tick)/1e9
        z=row.z; solver_s=row.solver_s; st=string(termination_status(c.m))
    end
    pmax=[d[:P_B_R_pu][j] for j in d[:Bset][idx]]
    off=minimum(pmax.-abs.(z))
    rows[w]=(;z,status=st,solver_s,wall)
    @printf("COORD w=%d batteries=%d status=%s solver_s=%.3f wall_s=%.3f min_offset_from_power_limit=%.3e pu\n",w,length(idx),st,solver_s,wall,off)
    flush(stdout)
end
serialize(ARGS[5],(;tol=get(ENV,"CONIC_TOL","1e-8"),rows,base=d[:kVA_B]))

# tADMM's own solves with a conic solver instead of Ipopt
# (SC_STAGE_SOLVER=mosek|gurobi|clarabel). Included by storage_coordinator_actor.jl.
#
# The period OPF states the cone explicitly (rotated second-order cone) and keeps
# every original bound; the battery step is the same small quadratic program.
# A conic interior-point solve cannot start from the previous iterate, so each
# iteration solves every period from scratch.
const SC_STAGE_SOLVER=get(ENV,"SC_STAGE_SOLVER","ipopt")
SC_STAGE_SOLVER=="mosek" && @eval using MosekTools
SC_STAGE_SOLVER=="gurobi" && @eval using Gurobi
SC_STAGE_SOLVER=="clarabel" && @eval using Clarabel

# Same tolerances as the centralized conic baseline (conic_baseline.jl).
function stage_optimizer(;threads=1)
    tol=parse(Float64,get(ENV,"CONIC_TOL","1e-8"))
    if SC_STAGE_SOLVER=="mosek"
        return optimizer_with_attributes(Main.MosekTools.Optimizer,"QUIET"=>true,"MSK_IPAR_NUM_THREADS"=>threads,
            "MSK_DPAR_INTPNT_CO_TOL_REL_GAP"=>tol,"MSK_DPAR_INTPNT_CO_TOL_PFEAS"=>tol,"MSK_DPAR_INTPNT_CO_TOL_DFEAS"=>tol,
            "MSK_DPAR_INTPNT_QO_TOL_REL_GAP"=>tol,"MSK_DPAR_INTPNT_QO_TOL_PFEAS"=>tol,"MSK_DPAR_INTPNT_QO_TOL_DFEAS"=>tol)
    elseif SC_STAGE_SOLVER=="gurobi"
        return optimizer_with_attributes(Main.Gurobi.Optimizer,"OutputFlag"=>0,"Threads"=>threads,"Method"=>2,"Crossover"=>0,
            "BarConvTol"=>tol,"BarQCPConvTol"=>tol,("FeasibilityTol"=>parse(Float64,ENV["CONIC_FEASTOL"]) for _ in 1:haskey(ENV,"CONIC_FEASTOL"))...)
    elseif SC_STAGE_SOLVER=="clarabel"
        return optimizer_with_attributes(Main.Clarabel.Optimizer,"verbose"=>false,"max_threads"=>threads,
            "tol_gap_abs"=>tol,"tol_gap_rel"=>tol,"tol_feas"=>tol,"max_iter"=>500)
    end
    error("no conic stage solver selected")
end
# SC_CONIC_ITER_OPTS="name=value;..." sets solver parameters for the period solves inside
# the iterations only (e.g. a looser barrier tolerance, Presolve=0); the repair, which
# produces the reported dispatch, runs with the strict settings above, and the battery
# step is never changed.
function conic_iter_opts(var="SC_CONIC_ITER_OPTS")
    raw=strip(get(ENV,var,""))
    isempty(raw) && return Pair{String,Any}[]
    out=Pair{String,Any}[]
    for kv in split(raw,";"); isempty(strip(kv)) && continue
        k,v=strip.(split(kv,"=")); x=tryparse(Int,v); x===nothing && (x=parse(Float64,v)); push!(out,String(k)=>x)
    end
    return out
end
function conic_set_iter!(s)
    opts=conic_iter_opts(); isempty(opts) && return nothing
    strict=Pair{String,Any}[k=>get_attribute(s.m,k) for (k,_) in opts]
    for (k,v) in opts; set_attribute(s.m,k,v); end
    return (;iter=opts,strict)
end
conic_mode!(s,which)=(s.opts===nothing || for (k,v) in getfield(s.opts,which); set_attribute(s.m,k,v); end; nothing)
conic_ok(m)=termination_status(m) in (MOI.OPTIMAL,MOI.ALMOST_OPTIMAL,MOI.LOCALLY_SOLVED)
# A conic solve that stalls short of its tolerance still returns its last point.
# Inside the iterations that point is used and the event is printed
# (SC_CONIC_INEXACT); the repair, which produces the reported dispatch, accepts
# only a solve that met the tolerance.
function conic_usable(m,what)
    conic_ok(m) && return true
    (result_count(m)>=1 && has_values(m) && all(isfinite,value.(all_variables(m)))) || return false
    println("SC_CONIC_INEXACT ",what," status=",termination_status(m)); flush(stdout)
    return true
end
conic_strict(m)=termination_status(m) in (MOI.OPTIMAL,MOI.LOCALLY_SOLVED)

function make_power_stage_conic(d,t;rho)
    ns=d[:Nset]; es=d[:Lset]; bs=d[:Bset]; ds=d[:Dset]
    loads=Set(d[:NLset]); batteries=Set(bs); ders=Set(ds)
    root=d[:substationBus]; dt=d[:delta_t_h]; base=d[:kVA_B]
    m=Model(stage_optimizer())
    @variable(m,ps>=0); @variable(m,qs)
    @variable(m,p[es]); @variable(m,q[es]); @variable(m,v[ns]); @variable(m,ell[es]>=0)
    @variable(m,qd[ds]); @variable(m,pb[bs])
    @constraint(m,ps==sum(p[e] for e in d[:L1set]))
    @constraint(m,qs==sum(q[e] for e in d[:L1set]))
    for j in d[:Nm1set]
        e=(d[:parent][j],j)
        pl=j in loads ? d[:p_L_pu][j,t] : 0.0; ql=j in loads ? d[:q_L_pu][j,t] : 0.0
        pd=j in ders ? d[:p_D_pu][j,t] : 0.0
        @constraint(m,sum(p[(j,k)] for k in d[:children][j];init=0.0)-p[e]+d[:rdict_pu][e]*ell[e]==(j in batteries ? pb[j] : 0.0)+pd-pl)
        qcap=haskey(get(d,:qC_pu,Dict{Int,Float64}()),j) ? d[:qC_pu][j]*v[j] : 0.0   # fixed capacitor, q = qC * v
        @constraint(m,sum(q[(j,k)] for k in d[:children][j];init=0.0)-q[e]+d[:xdict_pu][e]*ell[e]==(j in ders ? qd[j] : 0.0)-ql+qcap)
    end
    for e in es
        i,j=e; r=d[:rdict_pu][e]; x=d[:xdict_pu][e]
        @constraint(m,v[j]==v[i]-2*(r*p[e]+x*q[e])+(r^2+x^2)*ell[e])
        if get(ENV,"SC_CONIC_CONE","rsoc")=="quad"   # p^2+q^2 <= v*ell as a quadratic constraint (Gurobi reads it as a rotated cone)
            @constraint(m,p[e]^2+q[e]^2<=v[i]*ell[e])
        else
            @constraint(m,[0.5*v[i],ell[e],p[e],q[e]] in RotatedSecondOrderCone())
        end
    end
    @constraint(m,v[root]==1.05^2)
    for j in ns
        j==root && continue
        set_lower_bound(v[j],d[:Vminpu][j]^2); set_upper_bound(v[j],d[:Vmaxpu][j]^2)
    end
    for j in ds
        qmax=sqrt(max(0.0,d[:S_D_R][j]^2-d[:p_D_pu][j,t]^2))
        set_lower_bound(qd[j],-qmax); set_upper_bound(qd[j],qmax)
    end
    for j in bs
        set_lower_bound(pb[j],-d[:P_B_R_pu][j]); set_upper_bound(pb[j],d[:P_B_R_pu][j])
    end
    # SC_CONIC_OBJ_SCALE=auto divides the period objective by base*dt*max(price), so the import
    # cost per p.u. is at most 1 whatever the horizon. Exact (same minimizer); it keeps the
    # conic solver's tolerances, which are relative to the objective and duals, on one scale.
    osc=get(ENV,"SC_CONIC_OBJ_SCALE","1")=="auto" ? 1/(base*dt*maximum(d[:LoadShapeCost])) : 1.0
    # SC_CONIC_OBJ_SHIFT=1 prices the import above the period's net load (a constant), through a
    # variable, so the objective the solver sees is the cost of losses and battery moves only.
    # Exact (same minimizer); a relative gap of 1e-8 then resolves the battery and loss terms
    # instead of being spent on a large constant import (large10k imports about 1000 p.u.).
    if get(ENV,"SC_CONIC_OBJ_SHIFT","0")=="1"
        net=sum((d[:p_L_pu][j,t] for j in d[:NLset]);init=0.0)-sum((d[:p_D_pu][j,t] for j in ds);init=0.0)
        @variable(m,pw); @constraint(m,pw==ps-net)
        @variable(m,loss); @constraint(m,loss==pw+sum(pb[j] for j in bs;init=0.0))   # import = net load - battery + loss
        cost=@expression(m,d[:LoadShapeCost][t]*base*dt*pw)
    else
        cost=@expression(m,d[:LoadShapeCost][t]*base*dt*ps)
    end
    # SC_CONIC_PB_EPI=1 gives each battery its own epigraph w_j >= pb_j^2 (a 3-dimensional rotated
    # cone), so the iteration objective below is linear: a new rho or u - z then changes only
    # objective coefficients, instead of a quadratic objective the conic solver cannot take directly
    # (JuMP re-bridges it into one cone over all batteries each iteration). Exact: the coefficient
    # of w_j is positive, so w_j = pb_j^2 at the optimum.
    w=nothing
    if get(ENV,"SC_CONIC_PB_EPI","0")=="1"
        @variable(m,w[bs]>=0)
        for j in bs; @constraint(m,[w[j],0.5,pb[j]] in RotatedSecondOrderCone()); end
    end
    s=(;m,t,ps,qs,p,q,v,ell,qd,pb,w,osc,cb=d[:C_B]*base^2*dt,cost,vars=all_variables(m),layout=physical_layout(d),conic=true)
    return merge(s,(;opts=conic_set_iter!(s)))
end

function power_stage_step_conic!(s,d,zt,ut,rho)
    bs=d[:Bset]
    if s.w===nothing
        @objective(s.m,Min,s.osc*(s.cost+sum((s.cb+rho/2)*s.pb[j]^2+rho*(ut[n]-zt[n])*s.pb[j] for (n,j) in enumerate(bs))))
    else
        @objective(s.m,Min,s.osc*(s.cost+sum((s.cb+rho/2)*s.w[j]+rho*(ut[n]-zt[n])*s.pb[j] for (n,j) in enumerate(bs))))
    end
    optimize!(s.m)
    conic_usable(s.m,"stage $(s.t)") || error("stage $(s.t) failed: $(termination_status(s.m))")
    return [value(s.pb[j]) for j in bs],solve_time(s.m),0
end

function repair_stage_conic!(s,d,zt)
    bs=d[:Bset]
    for (n,j) in enumerate(bs); fix(s.pb[j],zt[n];force=true); end
    # With SC_CONIC_OBJ_SHIFT=1 the batteries are fixed here, so the import above net load minus
    # battery output is the line loss, a variable of its own: pricing only it differs from the
    # import cost by a constant, and the relative gap then resolves the losses themselves. Exact.
    if get(ENV,"SC_CONIC_OBJ_SHIFT","0")=="1"
        @objective(s.m,Min,s.osc*d[:LoadShapeCost][s.t]*d[:kVA_B]*d[:delta_t_h]*s.m[:loss])
    else
        @objective(s.m,Min,s.osc*s.cost)
    end
    conic_mode!(s,:strict)
    # SC_CONIC_REPAIR_OPTS="name=value;...": parameters for the repair solve only (e.g. a tighter
    # interior-point tolerance, so that cones on near-lossless branches are left tight).
    ropts=conic_iter_opts("SC_CONIC_REPAIR_OPTS"); rkeep=Pair{String,Any}[k=>get_attribute(s.m,k) for (k,_) in ropts]
    for (k,v) in ropts; set_attribute(s.m,k,v); end
    optimize!(s.m)
    strict=conic_strict(s.m); ok=has_values(s.m) && all(isfinite,value.(s.vars))
    u=ok ? stage_dispatch(s,d) : Float64[]; status=string(termination_status(s.m)); solver_s=solve_time(s.m)
    for (k,v) in rkeep; set_attribute(s.m,k,v); end
    conic_mode!(s,:iter)   # after reading the results: changing a parameter discards them
    for j in bs
        unfix(s.pb[j]); set_lower_bound(s.pb[j],-d[:P_B_R_pu][j]); set_upper_bound(s.pb[j],d[:P_B_R_pu][j])
    end
    return (;ok,strict,status,u,solver_s)
end

function make_coordinator_conic(d;idx=eachindex(d[:Bset]))
    T=d[:T]; bs=d[:Bset][idx]; dt=d[:delta_t_h]; nb=length(bs)
    m=Model(stage_optimizer())
    # SC_CONIC_BATTERY_OPTS="name=value;...": parameters for the battery step only. With MOSEK at
    # 1e-8 the step's z is off by ~2e-5 p.u. RMS, which is the tADMM residual floor on large10k;
    # Tolerance 1e-10 cuts that 250-fold for ~0.07 s per step. MOSEK gets the step's quadratic objective
    # as a cone (JuMP bridges it), so its CONIC tolerances (MSK_DPAR_INTPNT_CO_TOL_*) are the ones that act.
    for (k,v) in conic_iter_opts("SC_CONIC_BATTERY_OPTS"); set_attribute(m,k,v); end
    @variable(m,z[1:nb,1:T]); @variable(m,b[1:nb,1:T]); scd=AffExpr[]
    pcs=Matrix{Any}(nothing,nb,T); pds=Matrix{Any}(nothing,nb,T)
    for (n,j) in enumerate(bs),t in 1:T
        set_lower_bound(z[n,t],-d[:P_B_R_pu][j]); set_upper_bound(z[n,t],d[:P_B_R_pu][j])
        set_lower_bound(b[n,t],d[:soc_min][j]*d[:B_R_pu][j]); set_upper_bound(b[n,t],d[:soc_max][j]*d[:B_R_pu][j])
        eta=sc_eta()
        if eta<1   # as make_coordinator: charge and discharge powers, small throughput term
            pc=@variable(m,lower_bound=0,upper_bound=d[:P_B_R_pu][j]); pd=@variable(m,lower_bound=0,upper_bound=d[:P_B_R_pu][j])
            @constraint(m,z[n,t]==pd-pc)
            @constraint(m,b[n,t]==(t==1 ? d[:B0_pu][j] : b[n,t-1])+dt*(eta*pc-pd/eta))
            push!(scd,pc+pd); pcs[n,t]=pc; pds[n,t]=pd
        else
            @constraint(m,b[n,t]==(t==1 ? d[:B0_pu][j] : b[n,t-1])-dt*z[n,t])
        end
    end
    return (;m,z,b,pcs,pds,scd=sum(scd;init=AffExpr(0.0)),vars=all_variables(m),conic=true)
end

function coordinator_step_conic!(c,d,idx,target;pinned=Dict{Int,Vector{Float64}}())
    limits=[d[:P_B_R_pu][j] for j in d[:Bset][idx]]
    for (t,p) in pinned, n in eachindex(p); fix(c.z[n,t],p[n];force=true); end
    @objective(c.m,Min,sum(c.z[i]^2-2*target[i]*c.z[i] for i in eachindex(target))+1e-6*c.scd)
    optimize!(c.m)
    ok=conic_usable(c.m,"battery step"); z=ok ? value.(c.z) : zeros(0,0); solver_s=solve_time(c.m)
    simultaneous=0.0; changed=0
    if ok && !isempty(pinned) && get(ENV,"SC_PIN_NET","0")=="1" && c.pcs[1,1]!==nothing   # as sc_zstep_pinned!
        eta=sc_eta(); tol=parse(Float64,get(ENV,"SC_PIN_NET_TOL","1e-7"))
        for n in axes(z,1), t in axes(z,2)
            pc=value(c.pcs[n,t]); pd=value(c.pds[n,t]); both=min(pc,pd); simultaneous=max(simultaneous,both)
            both>tol || continue
            e=eta*pc-pd/eta; z[n,t]=e>=0 ? -e/eta : -e*eta; changed+=1
        end
    end
    for (t,p) in pinned, n in eachindex(p)
        unfix(c.z[n,t]); set_lower_bound(c.z[n,t],-limits[n]); set_upper_bound(c.z[n,t],limits[n])
    end
    return (;ok,z,solver_s,simultaneous,changed)
end

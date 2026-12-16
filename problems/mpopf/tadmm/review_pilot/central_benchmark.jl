# Centralized solver benchmark, one configuration per process: is centralized MOSEK faster
# than Ipopt/MA57 at comparable final accuracy?
#
#   julia --project=conic_env central_benchmark.jl system T outdir solver reps
#
# solver = ipopt: model.jl's centralized model, as the lean driver solves it (screening from
#   TADMM_SCREEN, load-flow start, tol 1e-9, MA57 through TADMM_IPOPT_OPTIONS). Ipopt's own
#   log of every solve goes to ipopt_rep<k>.log.
# solver = mosek: conic_baseline.jl's model (CONIC_SCREEN, CONIC_OBJ_SCALE, CONIC_PB_EPI), with
#   BENCH_GAP, BENCH_PFEAS, BENCH_DFEAS (MSK_DPAR_INTPNT_CO_TOL_REL_GAP / _PFEAS / _DFEAS) and
#   BENCH_THREADS. MOSEK's log goes to stdout between MOSEK_LOG_BEGIN/END markers.
#
# Solve 0 is a warm-up: it absorbs compilation and is reported apart. Solves 1..reps are timed,
# each on a freshly built model (a solver may return at once on an unchanged model). Kept apart:
# build_s (JuMP model construction), wall_s (the optimize! call: copy to the solver plus the
# solve) and solver_s (the solver's own reported time). Every returned point, whatever its
# status, is evaluated against the original model by evaluate_original(), independent of the
# solver's residuals; rep 1's dispatch is saved as central_dispatch.jls for the OpenDSS replay.
const T_LOAD0=time_ns()
include("conic_baseline.jl")   # model.jl and both models; loads MosekTools when ARGS[4]=="mosek"
using SHA
const LOAD_S=(time_ns()-T_LOAD0)/1e9

# Original model, every constraint family on its own. Units: kW / kVAr for power residuals,
# kWh for energy, pu^2 for squared voltage.
function evaluate_original(d,us,bb)
    (;ix,bp,ep,bat,der,root,loads)=physical_layout(d)
    kva=d[:kVA_B]; dt=d[:delta_t_h]
    flow=0.0; rootv=0.0; vb=0.0; psb=0.0; ellb=0.0; qderb=0.0; pbb=0.0; socb=0.0; socint=0.0; dyn=0.0
    conev=0.0; conevrel=0.0; slack=0.0; slackrel=0.0; slackloss=0.0; slackkw=0.0; obj=0.0
    energy=[d[:B0_pu][j] for j in d[:Bset]]
    for t in 1:d[:T]
        u=us[t]; p=u[ix.P]; q=u[ix.Q]; ell=u[ix.ell]; v=u[ix.v]; pb=u[ix.pb]
        flow=max(flow,abs(u[ix.ps]-sum(p[ep[e]] for e in d[:L1set])),abs(u[ix.qs]-sum(q[ep[e]] for e in d[:L1set])))
        rootv=max(rootv,abs(v[bp[root]]-1.05^2))
        psb=max(psb,-u[ix.ps])
        for j in d[:Nm1set]
            e=(d[:parent][j],j); n=ep[e]
            pl=j in loads ? d[:p_L_pu][j,t] : 0.0; ql=j in loads ? d[:q_L_pu][j,t] : 0.0
            pd=haskey(der,j) ? d[:p_D_pu][j,t] : 0.0
            pbat=haskey(bat,j) ? pb[bat[j]] : 0.0
            qmax=haskey(der,j) ? sqrt(max(0.0,d[:S_D_R][j]^2-pd^2)) : 0.0
            qd=haskey(der,j) ? u[ix.qnorm[der[j]]]*qmax : 0.0
            haskey(der,j) && (qderb=max(qderb,abs(qd)-qmax))
            haskey(get(d,:qC_pu,Dict{Int,Float64}()),j) && (qd+=d[:qC_pu][j]*v[bp[j]])
            flow=max(flow,abs(sum(p[ep[(j,k)]] for k in d[:children][j];init=0.0)-p[n]+d[:rdict_pu][e]*ell[n]-pbat-pd+pl),
                abs(sum(q[ep[(j,k)]] for k in d[:children][j];init=0.0)-q[n]+d[:xdict_pu][e]*ell[n]-qd+ql))
        end
        for (n,e) in enumerate(d[:Lset])
            i,j=e; r=d[:rdict_pu][e]; x=d[:xdict_pu][e]
            flow=max(flow,abs(v[bp[j]]-v[bp[i]]+2*(r*p[n]+x*q[n])-(r^2+x^2)*ell[n]))
            s2=p[n]^2+q[n]^2; cg=v[bp[i]]*ell[n]-s2
            if cg<0   # cone violated: infeasible for the relaxation
                conev=max(conev,-cg); conevrel=max(conevrel,-cg/max(s2,1e-12))
            else      # cone slack: feasible, but ell above the current the flows imply
                slack=max(slack,cg); slackrel=max(slackrel,cg/max(v[bp[i]]*ell[n],1e-12))
                slackloss+=r*cg/v[bp[i]]*kva*dt; slackkw=max(slackkw,r*cg/v[bp[i]]*kva)
            end
            ellb=max(ellb,-ell[n])
        end
        for (n,j) in enumerate(d[:Nset])
            vb=max(vb,d[:Vminpu][j]^2-v[n],v[n]-d[:Vmaxpu][j]^2)
        end
        for (n,j) in enumerate(d[:Bset])
            prev=t==1 ? d[:B0_pu][j] : bb[n,t-1]
            dyn=max(dyn,abs(bb[n,t]-prev+dt*battery_drain(pb[n])))   # one action per period
            energy[n]-=dt*battery_drain(pb[n])
            lo=d[:soc_min][j]*d[:B_R_pu][j]; hi=d[:soc_max][j]*d[:B_R_pu][j]
            pbb=max(pbb,abs(pb[n])-d[:P_B_R_pu][j])
            socb=max(socb,lo-bb[n,t],bb[n,t]-hi); socint=max(socint,lo-energy[n],energy[n]-hi)
        end
        obj+=d[:LoadShapeCost][t]*kva*dt*u[ix.ps]+d[:C_B]*kva^2*dt*sum(abs2,pb)
    end
    return (;objective=obj,flow_eq_kw=flow*kva,root_v_pu2=rootv,v_bound_pu2=max(vb,0.0),ps_bound_kw=max(psb,0.0)*kva,
        ell_bound=max(ellb,0.0),q_der_bound_kvar=max(qderb,0.0)*kva,pb_bound_kw=max(pbb,0.0)*kva,
        soc_bound_kwh=max(socb,0.0)*kva,soc_integrated_bound_kwh=max(socint,0.0)*kva,battery_dyn_kwh=dyn*kva,
        cone_violation=conev,cone_violation_rel=conevrel,cone_slack_max=slack,cone_slack_rel_max=slackrel,
        cone_slack_loss_kwh=slackloss,cone_slack_max_kw=slackkw)
end

function mosek_optimizer()
    optimizer_with_attributes(Main.MosekTools.Optimizer,"QUIET"=>false,
        "MSK_IPAR_NUM_THREADS"=>parse(Int,ENV["BENCH_THREADS"]),
        "MSK_DPAR_INTPNT_CO_TOL_REL_GAP"=>parse(Float64,ENV["BENCH_GAP"]),
        "MSK_DPAR_INTPNT_CO_TOL_PFEAS"=>parse(Float64,ENV["BENCH_PFEAS"]),
        "MSK_DPAR_INTPNT_CO_TOL_DFEAS"=>parse(Float64,ENV["BENCH_DFEAS"]))
end

function bench_main()
    system=ARGS[1]; T=parse(Int,ARGS[2]); out=abspath(ARGS[3]); solver=ARGS[4]; reps=parse(Int,ARGS[5])
    solver in ("ipopt","mosek") || error("solver must be ipopt or mosek")
    mkpath(out)
    datafile=abspath(joinpath(SHARED,"..","..","results","network_filterddp","network_data_$(system)_T$(T)_periodic.jls"))
    d=deserialize(datafile); profile=apply_review_cb!(d,system)
    inst=joinpath(dirname(out),"instance.jls"); isfile(inst) || serialize(inst,d)
    base=d[:kVA_B]; dt=d[:delta_t_h]
    osc=(solver=="mosek" && get(ENV,"CONIC_OBJ_SCALE","1")=="auto") ? 1/(base*dt*maximum(d[:LoadShapeCost][t] for t in 1:T)) : 1.0
    println("BENCH_HOST host=",gethostname()," time=",now()," julia=",VERSION," pid=",getpid()," system=",system," T=",T,
        " solver=",solver," reps=",reps," eta=",sc_eta()," C_B=",d[:C_B]," load_s=",round(LOAD_S,digits=2))
    println("BENCH_DATA file=",datafile," sha256=",bytes2hex(open(sha256,datafile)))
    if solver=="ipopt"
        println("BENCH_SETTINGS screen=",join(sort!(collect(tadmm_screen(d).flags)),',')," linear_solver=",get(ENV,"TADMM_LINEAR_SOLVER","ma57"),
            " ipopt_options=",get(ENV,"TADMM_IPOPT_OPTIONS","")," tol=1e-9 constr_viol_tol=1e-9 compl_inf_tol=1e-8 start=loadflow")
    else
        println("BENCH_SETTINGS screen=",get(ENV,"CONIC_SCREEN","0")=="1" ? join(sort!(collect(tadmm_screen(d).flags)),',') : "none",
            " threads=",ENV["BENCH_THREADS"]," rel_gap=",ENV["BENCH_GAP"]," pfeas=",ENV["BENCH_PFEAS"]," dfeas=",ENV["BENCH_DFEAS"],
            " obj_scale=",get(ENV,"CONIC_OBJ_SCALE","1")," pb_epi=",get(ENV,"CONIC_PB_EPI","0")," cone=",get(ENV,"SC_CONIC_CONE","rsoc"),
            " mosek_version=",try string(Main.MosekTools.Mosek.getversion()) catch; "unknown" end)
    end
    flush(stdout)
    rows=String[]
    hdr="rep,build_s,wall_s,solver_s,status,raw_status,primal_status,dual_status,iterations,solver_objective,solver_dual_objective,"*
        "objective,flow_eq_kw,root_v_pu2,v_bound_pu2,ps_bound_kw,ell_bound,q_der_bound_kvar,pb_bound_kw,soc_bound_kwh,"*
        "soc_integrated_bound_kwh,battery_dyn_kwh,cone_violation,cone_violation_rel,cone_slack_max,cone_slack_rel_max,"*
        "cone_slack_loss_kwh,cone_slack_max_kw,original_primal,dispatch_sha256,maxrss_gb"
    for rep in 0:reps
        GC.gc(); GC.gc()
        b0=time_ns()
        s=solver=="ipopt" ? make_model(d,collect(1:T)) : make_conic_model(d,mosek_optimizer())
        build_s=(time_ns()-b0)/1e9
        if solver=="ipopt"
            set_optimizer_attribute(s.m,"output_file",joinpath(out,"ipopt_rep$(rep).log"))
            set_optimizer_attribute(s.m,"file_print_level",5)
        else
            println("MOSEK_LOG_BEGIN rep=",rep); flush(stdout)
        end
        tick=time_ns(); optimize!(s.m); wall=(time_ns()-tick)/1e9
        solver=="mosek" && (flush(stdout); println("MOSEK_LOG_END rep=",rep))
        st=string(termination_status(s.m)); raw=replace(string(raw_status(s.m)),','=>';')
        ps_=string(primal_status(s.m)); ds_=string(dual_status(s.m))
        iters=try MOI.get(s.m,MOI.BarrierIterations()) catch; -1 end
        solver_s=try solve_time(s.m) catch; NaN end
        sobj=try objective_value(s.m)/osc catch; NaN end
        dobj=try dual_objective_value(s.m)/osc catch; NaN end
        if !has_values(s.m)
            @printf("BENCH rep=%d status=%s wall_s=%.3f no solution\n",rep,st,wall)
            push!(rows,join((rep,build_s,wall,solver_s,st,raw,ps_,ds_,iters,sobj,dobj,fill("NaN",18)...,"none",Sys.maxrss()/2^30),','))
            s=nothing; continue
        end
        us,bb=dispatch([s],d); ev=evaluate_original(d,us,bb); pm=physical_metrics(d,us,bb)
        h=bytes2hex(sha256(reinterpret(UInt8,vcat(us...,vec(bb)))))
        if rep==1
            serialize(joinpath(out,"central_dispatch.jls"),Dict(:system=>system,:T=>T,:objective=>ev.objective,:u=>us,:B=>bb,
                :eta=>sc_eta(),:status=>st,:solver=>solver))
        end
        @printf("BENCH rep=%d status=%s iterations=%d build_s=%.3f wall_s=%.3f solver_s=%.3f objective=%.10f dual_objective=%.10f flow_eq_kw=%.2e battery_dyn_kwh=%.2e v_bound=%.2e cone_violation=%.2e cone_slack_max=%.2e cone_slack_loss_kwh=%.3e original_primal=%.2e maxrss_gb=%.2f\n",
            rep,st,iters,build_s,wall,solver_s,ev.objective,dobj,ev.flow_eq_kw,ev.battery_dyn_kwh,ev.v_bound_pu2,ev.cone_violation,
            ev.cone_slack_max,ev.cone_slack_loss_kwh,pm.original_primal,Sys.maxrss()/2^30)
        flush(stdout)
        push!(rows,join((rep,build_s,wall,solver_s,st,raw,ps_,ds_,iters,sobj,dobj,ev.objective,ev.flow_eq_kw,ev.root_v_pu2,
            ev.v_bound_pu2,ev.ps_bound_kw,ev.ell_bound,ev.q_der_bound_kvar,ev.pb_bound_kw,ev.soc_bound_kwh,ev.soc_integrated_bound_kwh,
            ev.battery_dyn_kwh,ev.cone_violation,ev.cone_violation_rel,ev.cone_slack_max,ev.cone_slack_rel_max,ev.cone_slack_loss_kwh,
            ev.cone_slack_max_kw,pm.original_primal,h,Sys.maxrss()/2^30),','))
        s=nothing; us=nothing; bb=nothing
    end
    open(joinpath(out,"bench.csv"),"w") do io
        println(io,hdr); foreach(r->println(io,r),rows)
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && bench_main()

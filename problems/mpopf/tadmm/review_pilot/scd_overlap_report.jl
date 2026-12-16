# Simultaneous charge/discharge diagnostic for runs made with SC_DUMP_RAW=1.
# For the centralized (MA57) dispatch and tADMM's last battery step: raw overlap min(Pc,Pd),
# cumulative overlap, and the largest energy difference between the raw state of charge and
# executing the same net power with one charge or discharge action per period. Then the final
# dispatch (what is handed to OpenDSS): its overlap, energy difference and original objective.
# usage: julia --project=<review_pilot> scd_overlap_report.jl run_dir [run_dir ...]
include(joinpath(@__DIR__,"model.jl"))
using Serialization, Printf
const FLAG_KWH=1e-3

single_action(d,bs,net,eta)=begin   # energy (p.u.h) from net power, one action per period
    nb,T=size(net); B=zeros(nb,T); dt=d[:delta_t_h]
    for n in 1:nb; e=d[:B0_pu][bs[n]]; for t in 1:T; e-=dt*battery_drain(net[n,t],eta); B[n,t]=e; end; end
    B
end

function raw_metrics(tag,d,pc,pd,braw,eta)
    bs=d[:Bset]; base=d[:kVA_B]; dt=d[:delta_t_h]
    o=min.(pc,pd).*base; po,io=findmax(o)
    dev=abs.(braw.-single_action(d,bs,pd.-pc,eta)).*base; pdv,idv=findmax(dev)
    @printf("RAW %-16s peak_overlap_kW=%.4e (battery %d, t=%d) cumulative_overlap_kWh=%.4e max_SOC_change_kWh=%.4e (battery %d, t=%d) flag=%s cells_over_1Wh=%d\n",
        tag,po,bs[io[1]],io[2],sum(o)*dt,pdv,bs[idv[1]],idv[2],pdv>FLAG_KWH ? "YES" : "no",count(>(FLAG_KWH),dev))
end

function final_metrics(tag,d,disp)
    bs=d[:Bset]; base=d[:kVA_B]; eta=disp[:eta]; ix=physical_layout(d).ix
    net=reduce(hcat,[u[ix.pb] for u in disp[:u]])
    dev=abs.(disp[:B].-single_action(d,bs,net,eta)).*base; pdv,idv=findmax(dev)
    pm=physical_metrics(d,disp[:u],disp[:B])
    @printf("FINAL %-16s overlap_kW=0 (net powers only) max_SOC_change_kWh=%.4e (battery %d, t=%d) flag=%s original_objective=%.9f violation=%.3e\n",
        tag,pdv,bs[idv[1]],idv[2],pdv>FLAG_KWH ? "YES" : "no",pm.objective,pm.original_primal)
    return pm.objective
end

for dir in ARGS
    d=deserialize(joinpath(dir,"instance.jls")); println("== ",basename(dir))
    c=deserialize(joinpath(dir,"central_dispatch.jls")); eta=c[:eta]
    haskey(c,:pc_raw) ? raw_metrics("central(w=$(c[:central_cscd]))",d,c[:pc_raw],c[:pd_raw],c[:b_raw],eta) : println("RAW central: no raw powers saved")
    oc=final_metrics("central",d,c)
    f=joinpath(dir,"converged_dispatch.jls")
    if isfile(f)
        s=deserialize(f)
        if haskey(s,:pc_raw)
            raw_metrics("tadmm(C=$(s[:cscd]),$(s[:loss_form]))",d,s[:pc_raw],s[:pd_raw],s[:b_raw],eta)
            ch=abs.(s[:z_final].-s[:z_iter]).*d[:kVA_B]
            @printf("NET_REPLACED tadmm periods_changed=%d max_net_change_kW=%.4e\n",count(>(1e-9),ch),maximum(ch))
        else
            println("RAW tadmm: no raw powers saved")
        end
        ot=final_metrics("tadmm",d,s)
        @printf("GAP tadmm_vs_central_original_objective=%.3e\n",abs(ot-oc)/max(1.0,abs(oc)))
    else
        println("tADMM: no converged dispatch")
    end
end

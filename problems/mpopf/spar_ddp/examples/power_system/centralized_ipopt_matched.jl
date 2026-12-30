# Centralized JuMP/Ipopt solve of EXACTLY the instance FilterDDP solves.
#
# The centralized timings in the TPEC paper (problems/mpopf/spar_ddp/results/centralized_ipopt/,
# including the large10k T = 48 "knee" at 8262 s) were measured on the tADMM
# instance family: C_B ~ 8.8e-8 and the pre-2026-09-15 price sampling. The
# FilterDDP diagonal-Hessian results use the periodic profile and C_B = 1e-3.
# Those are different optimization problems, so neither set of timings can be
# raced against the other. This driver closes the gap: it reads the same
# network_data_<system>_T<T><tag>.jls the FilterDDP driver reads, and applies
# the same C_B override, selected by the SAME environment variables
# (REDUCED_PROFILE, REDUCED_CB) as ieee123c_filterddp.jl, so the two cannot
# drift apart.
#
# The model is ieee123c_ipopt_matrix_diagnostic.jl's -- a line-for-line
# transcription of the FilterDDP driver's formulation (cost + C_B battery term,
# BFM with the SOC relaxation as an inequality, free terminal SOC). Ipopt
# options mirror problems/mpopf/tadmm/root_level/run_bf.jl, which produced the paper's
# centralized sweep: defaults plus max_iter = 5000.
#
#   REDUCED_PROFILE=periodic REDUCED_CB=1e-3 \
#   julia --startup-file=no --project=problems/mpopf/spar_ddp \
#         problems/mpopf/spar_ddp/examples/power_system/centralized_ipopt_matched.jl <system> <T> [ipopt_log]
#
# Prints one parseable CENTRAL_IPOPT line.

using Ipopt
using JuMP
using LinearAlgebra
using Printf
using Serialization

const REPO = normpath(joinpath(@__DIR__, "..", "..", "..", "..", ".."))
const MOI = JuMP.MOI
include(joinpath(@__DIR__, "terminal_soc_penalty.jl"))
include(joinpath(@__DIR__, "voltage_screening.jl"))
include(joinpath(@__DIR__, "loadflow_start.jl"))
include(joinpath(@__DIR__, "control_layout.jl"))

system = length(ARGS) >= 1 ? ARGS[1] : "ieee123C_1ph"
T = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 3
ptag = haskey(ENV, "REDUCED_PROFILE") ? "_" * ENV["REDUCED_PROFILE"] : ""
datafile = joinpath(REPO, "problems", "mpopf", "spar_ddp", "results", "network_filterddp",
                    "network_data_$(system)_T$(T)$(ptag).jls")
ipopt_log = length(ARGS) >= 3 ? ARGS[3] :
    joinpath(REPO, "problems", "mpopf", "spar_ddp", "results", "centralized_ipopt_matched", "$(system)_T$(T)$(ptag)_ipopt.log")
mkpath(dirname(ipopt_log))

wall_start = time()
data = deserialize(datafile)
haskey(ENV, "REDUCED_CB") && (data[:C_B] = battery_cb(system, ENV["REDUCED_CB"]))  # a number, or "system"

Nset, Lset, Bset, Dset = data[:Nset], data[:Lset], data[:Bset], data[:Dset]
Tset = 1:T
root, nonroot = data[:substationBus], data[:Nm1set]
dt, pbase = data[:delta_t_h], data[:kVA_B]

build_start = time()
# CENTRAL_SOLVER=mosek or clarabel solve the same model as an explicit conic program:
# the cone P^2 + Q^2 <= v ell as the rotated cone 2 (v/2) ell >= P^2 + Q^2 and, for MOSEK
# (which takes no quadratic objective beside cones), each quadratic cost through its own
# three-dimensional cone, w >= P_B^2. Both restatements are exact. Settings of the conic
# solvers: CONIC_THREADS (default 1), CONIC_TOL (default 1e-6: MOSEK's and Clarabel's gap and
# feasibility tolerances; Gurobi's own defaults are 1e-6 already, except its linear barrier
# gap), CONIC_OBJ_SCALE (MOSEK only, a factor on the objective; the reported objective is
# recomputed from the dispatch). Every conic run prints a CONIC_RESIDUALS line, the largest
# violations of the original model at the returned point.
# CENTRAL_SOLVER=gurobi solves the same JuMP model with Gurobi instead (the
# model is a convex QCQP: quadratic cost, rotated second-order cones). Run it
# from an optional environment that has Gurobi installed. Its result lines are tagged
# CENTRAL_GUROBI, so nothing can mistake them for an Ipopt reference, and its
# log (presolve statistics included) goes to the same log path.
#   GUROBI_EXTRA_OPTIONS="Method=2;Crossover=0;Threads=1"
# MOSEK_EXTRA_OPTIONS takes MOSEK's parameters in the same way ("MSK_IPAR_INTPNT_SOLVE_FORM=2").
# Gurobi recognises the cone P^2 + Q^2 <= v ell only while v and ell are
# declared nonnegative, so with IPOPT_SCREEN it keeps those: every lower
# voltage limit (the substation's included) and ell >= 0 stay; the screened
# upper voltage limits and P_Subs >= 0 go, as for Ipopt.
central_solver = lowercase(get(ENV, "CENTRAL_SOLVER", "ipopt"))
central_solver in ("ipopt", "gurobi", "mosek", "clarabel") ||
    error("CENTRAL_SOLVER must be ipopt, gurobi, mosek or clarabel")
conic_solver = central_solver != "ipopt"
explicit_cone = central_solver in ("mosek", "clarabel")
result_tag = "CENTRAL_" * uppercase(central_solver)
conic_threads = parse(Int, get(ENV, "CONIC_THREADS", "1"))
conic_tol = parse(Float64, get(ENV, "CONIC_TOL", "1e-6"))
central_solver == "gurobi" && @eval using Gurobi
central_solver == "mosek" && @eval using MosekTools
central_solver == "clarabel" && @eval using Clarabel
conic_solver && println("CONIC_SETTINGS solver=", central_solver, " threads=", conic_threads, " tol=", conic_tol,
                        " objective_scale=", get(ENV, "CONIC_OBJ_SCALE", "1"))
if central_solver == "mosek"
    model = Model(MosekTools.Optimizer)
    set_optimizer_attribute(model, "MSK_IPAR_NUM_THREADS", conic_threads)
    for name in ("REL_GAP", "PFEAS", "DFEAS")
        set_optimizer_attribute(model, "MSK_DPAR_INTPNT_CO_TOL_" * name, conic_tol)
    end
    for kv in split(get(ENV, "MOSEK_EXTRA_OPTIONS", ""), ';'; keepempty=false)
        k, v = strip.(split(kv, '='; limit=2))
        val = something(tryparse(Int, v), tryparse(Float64, v), String(v))
        set_optimizer_attribute(model, String(k), val)
        println("MOSEK_OPTION ", k, "=", val)
    end
elseif central_solver == "clarabel"
    model = Model(Clarabel.Optimizer)
    set_optimizer_attribute(model, "max_threads", conic_threads)
    for name in ("tol_gap_abs", "tol_gap_rel", "tol_feas")
        set_optimizer_attribute(model, name, conic_tol)
    end
elseif central_solver == "gurobi"
    model = Model(Gurobi.Optimizer)
    set_optimizer_attribute(model, "LogFile", ipopt_log)
    set_optimizer_attribute(model, "Threads", conic_threads)
    for kv in split(get(ENV, "GUROBI_EXTRA_OPTIONS", ""), ';'; keepempty=false)
        k, v = strip.(split(kv, '='; limit=2))
        val = something(tryparse(Int, v), tryparse(Float64, v), String(v))
        set_optimizer_attribute(model, String(k), val)
        println("GUROBI_OPTION ", k, "=", val)
    end
else
    model = Model(Ipopt.Optimizer)
    set_optimizer_attribute(model, "print_level", 5)
    set_optimizer_attribute(model, "max_iter", 5000)
    set_optimizer_attribute(model, "print_timing_statistics", "yes")
    set_optimizer_attribute(model, "output_file", ipopt_log)
    # Extra Ipopt options, e.g. the linear solver:
    #   IPOPT_EXTRA_OPTIONS="linear_solver=ma57;hsllib=<dir>/libma57.dll;linear_system_scaling=none"
    # Values that parse as integers or floats are passed as numbers.
    for kv in split(get(ENV, "IPOPT_EXTRA_OPTIONS", ""), ';'; keepempty=false)
        k, v = strip.(split(kv, '='; limit=2))
        val = something(tryparse(Int, v), tryparse(Float64, v), String(v))
        set_optimizer_attribute(model, String(k), val)
        println("IPOPT_OPTION ", k, "=", val)
    end
end

@variable(model, P_Subs[Tset] >= 0)
@variable(model, Q_Subs[Tset])
@variable(model, P[Lset, Tset])
@variable(model, Q[Lset, Tset])
@variable(model, v[Nset, Tset])
@variable(model, ell[Lset, Tset] >= 0)
@variable(model, P_B[Bset, Tset])
@variable(model, B[Bset, Tset])
@variable(model, q_D[Dset, Tset])
# Battery losses, the DDP driver's model (control_layout.jl): charging and
# discharging powers, the net power P_B = P_d - P_c, and the energy they move.
eta = battery_efficiency()
lossy = eta < 1
if lossy
    @variable(model, 0 <= P_c[j in Bset, Tset] <= data[:P_B_R_pu][j])
    @variable(model, 0 <= P_d[j in Bset, Tset] <= data[:P_B_R_pu][j])
end
println("BATTERY_EFFICIENCY ", eta, " each way")

# Soft terminal SOC, same switch and same per-system gamma as the FilterDDP
# driver (terminal_soc_penalty.jl). B[j,t] is the energy at the END of period t,
# so B[j,T] is exactly the FilterDDP driver's B^T = x_T - dt*u_T[pb].
gammaT = terminal_soc_soft() ? gamma_terminal(system) : 0.0
objective_scale = central_solver == "mosek" ? parse(Float64, get(ENV, "CONIC_OBJ_SCALE", "1")) : 1.0
if central_solver == "mosek"
    @variable(model, w_B[Bset, Tset] >= 0)
    @variable(model, w_T[Bset] >= 0)
    @constraint(model, [j in Bset, t in Tset], [w_B[j,t], 0.5, P_B[j,t]] in RotatedSecondOrderCone())
    @constraint(model, [j in Bset], [w_T[j], 0.5, B[j,T] - data[:B0_pu][j]] in RotatedSecondOrderCone())
    @objective(model, Min, objective_scale * (
        sum(data[:LoadShapeCost][t] * pbase * dt * P_Subs[t] for t in Tset) +
        sum(data[:C_B] * pbase^2 * dt * w_B[j,t] for j in Bset, t in Tset) + gammaT * sum(w_T[j] for j in Bset)))
else
    @objective(model, Min,
        sum(data[:LoadShapeCost][t] * pbase * dt * P_Subs[t] for t in Tset) +
        sum(data[:C_B] * pbase^2 * dt * P_B[j,t]^2 for j in Bset, t in Tset) +
        gammaT * sum((B[j,T] - data[:B0_pu][j])^2 for j in Bset))
end

for t in Tset
    @constraint(model, P_Subs[t] == sum(P[e,t] for e in data[:L1set]))
    @constraint(model, Q_Subs[t] == sum(Q[e,t] for e in data[:L1set]))
    for j in nonroot
        incoming = (data[:parent][j], j)
        outgoing_p = sum(P[(j,k),t] for k in data[:children][j]; init=0.0)
        outgoing_q = sum(Q[(j,k),t] for k in data[:children][j]; init=0.0)
        pL = j in data[:NLset] ? data[:p_L_pu][j,t] : 0.0
        qL = j in data[:NLset] ? data[:q_L_pu][j,t] : 0.0
        pD = j in Dset ? data[:p_D_pu][j,t] : 0.0
        pb = j in Bset ? P_B[j,t] : 0.0
        qd = j in Dset ? q_D[j,t] : 0.0
        @constraint(model, outgoing_p - P[incoming,t] +
            data[:rdict_pu][incoming] * ell[incoming,t] == pb + pD - pL)
        if haskey(get(data, :qC_pu, Dict{Int,Float64}()), j)     # fixed capacitor: q = qC * v (parse_capacitors!)
            @constraint(model, outgoing_q - Q[incoming,t] +
                data[:xdict_pu][incoming] * ell[incoming,t] == qd - qL + data[:qC_pu][j] * v[j,t])
        else
            @constraint(model, outgoing_q - Q[incoming,t] +
                data[:xdict_pu][incoming] * ell[incoming,t] == qd - qL)
        end
    end
    for e in Lset
        i, j = e
        r, x = data[:rdict_pu][e], data[:xdict_pu][e]
        @constraint(model, v[j,t] == v[i,t] - 2(r*P[e,t] + x*Q[e,t]) +
            (r^2+x^2)*ell[e,t])
        if explicit_cone
            @constraint(model, [0.5*v[i,t], ell[e,t], P[e,t], Q[e,t]] in RotatedSecondOrderCone())
        else
            @constraint(model, P[e,t]^2 + Q[e,t]^2 <= v[i,t]*ell[e,t])
        end
    end
    @constraint(model, v[root,t] == 1.05^2)
    for j in Nset
        set_lower_bound(v[j,t], data[:Vminpu][j]^2)
        set_upper_bound(v[j,t], data[:Vmaxpu][j]^2)
    end
    for j in Dset
        qmax = sqrt(max(0.0, data[:S_D_R][j]^2 - data[:p_D_pu][j,t]^2))
        set_lower_bound(q_D[j,t], -qmax)
        set_upper_bound(q_D[j,t], qmax)
    end
    for j in Bset
        if !lossy                   # P_B = P_d - P_c is within the rating by itself
            set_lower_bound(P_B[j,t], -data[:P_B_R_pu][j])
            set_upper_bound(P_B[j,t], data[:P_B_R_pu][j])
        end
        set_lower_bound(B[j,t], data[:soc_min][j] * data[:B_R_pu][j])
        set_upper_bound(B[j,t], data[:soc_max][j] * data[:B_R_pu][j])
        if lossy
            before = t == 1 ? data[:B0_pu][j] : B[j,t-1]
            @constraint(model, P_B[j,t] == P_d[j,t] - P_c[j,t])
            @constraint(model, B[j,t] == before + dt*(eta*P_c[j,t] - P_d[j,t]/eta))
        elseif t == 1
            @constraint(model, B[j,t] == data[:B0_pu][j] - dt*P_B[j,t])
        else
            @constraint(model, B[j,t] == B[j,t-1] - dt*P_B[j,t])
        end
    end
end
# The exact bound reductions of the FilterDDP driver (FILTERDDP_SCREEN there,
# same item names; voltage_screening.jl), so that both solvers can be given
# the identical model. Off by default.
screening_start_ns = time_ns()
ipopt_screen = Set(String.(strip.(split(get(ENV, "IPOPT_SCREEN", ""), ','; keepempty=false))))
"all" in ipopt_screen && (ipopt_screen = Set(["substation", "vupper", "vlower", "ell", "psubs"]))
if !isempty(ipopt_screen)
    isempty(setdiff(ipopt_screen, ["substation", "vupper", "vlower", "ell", "psubs"])) ||
        error("IPOPT_SCREEN: unknown item in $(collect(ipopt_screen))")
    vs = voltage_screen(data, T)
    drop_lo = 0; drop_up = 0
    keep_cone = conic_solver     # v >= 0 and ell >= 0 stay (see above)
    for (n, j) in enumerate(vs.buses)
        fixed = j == root && "substation" in ipopt_screen
        if !keep_cone && (fixed || (j != root && "vlower" in ipopt_screen && !any(@view vs.keep_lo[n, :])))
            for t in Tset; delete_lower_bound(v[j,t]); end
            global drop_lo += 1
        end
        if fixed || (j != root && "vupper" in ipopt_screen && !any(@view vs.keep_up[n, :]))
            for t in Tset; delete_upper_bound(v[j,t]); end
            global drop_up += 1
        end
    end
    drop_ell = "ell" in ipopt_screen && !keep_cone
    drop_ell && for e in Lset, t in Tset; delete_lower_bound(ell[e,t]); end
    drop_ps = "psubs" in ipopt_screen && minimum(vs.psubs_min) > 0
    drop_ps && for t in Tset; delete_lower_bound(P_Subs[t]); end
    @printf("BOUND_SCREEN %s: voltage limits dropped %d lower, %d upper of %d buses; ell >= 0 dropped on %d lines; P_Subs >= 0 dropped: %s\n",
            join(sort!(collect(ipopt_screen)), ","), drop_lo, drop_up, length(Nset), drop_ell ? length(Lset) : 0, drop_ps)
end
# IPOPT_LOADFLOW_START=1: the starting point the FilterDDP driver gets from
screening_s = isempty(ipopt_screen) ? 0.0 : (time_ns() - screening_start_ns) / 1e9
# FILTERDDP_LOADFLOW_START (loadflow_start.jl): batteries idle, DERs at zero
# reactive power, and the power flow of each period. Ipopt's own options are
# left at their defaults (it still pushes the point inside the bounds).
powerflow_init_s = 0.0
if get(ENV, "IPOPT_LOADFLOW_START", "0") != "0"
    powerflow_start_ns = time_ns()
    for t in Tset
        vv, PP, QQ, LL, _ = get(ENV, "IPOPT_MATCH_DDP_START", "0") == "1" ?
            loadflow_initial_values(data, t) : loadflow_sweep(data, t)
        for (n, j) in enumerate(Nset); set_start_value(v[j,t], vv[n]); end
        ps0 = 0.0; qs0 = 0.0
        for (le, e) in enumerate(Lset)
            set_start_value(P[e,t], PP[le]); set_start_value(Q[e,t], QQ[le]); set_start_value(ell[e,t], LL[le])
            if e[1] == root
                ps0 += PP[le]; qs0 += QQ[le]
            end
        end
        set_start_value(P_Subs[t], ps0); set_start_value(Q_Subs[t], qs0)
        for j in Bset; set_start_value(P_B[j,t], 0.0); set_start_value(B[j,t], data[:B0_pu][j]); end
        lossy && for j in Bset
            s = battery_start(data[:P_B_R_pu][j], eta)
            set_start_value(P_c[j,t], s.pc); set_start_value(P_d[j,t], s.pd); set_start_value(P_B[j,t], s.pd - s.pc)
        end
        for j in Dset; set_start_value(q_D[j,t], 0.0); end
    end
    println("IPOPT_LOADFLOW_START applied")
    powerflow_init_s = (time_ns() - powerflow_start_ns) / 1e9
end
build_s = time() - build_start

# IPOPT_TRACE=1: record every iteration through Ipopt's intermediate callback
# (clock, objective, primal and dual infeasibility, barrier parameter) and
# print one IPOPT_ITER line per iteration after the solve. The time at which
# any looser criterion was first met can then be read from one run to the
# solver's own tolerance (ipopt_trace_posthoc.py), as near_opt_posthoc.py does
# for FilterDDP. The callback only stores six numbers; nothing is printed
# during the solve. The objective is the unscaled one of Ipopt's iteration
# table. inf_pr is Ipopt's internal primal infeasibility, which counts an
# inequality through its slack (d(x) - s); the iteration table prints the
# violation of the original constraints instead, which is zero whenever an
# inequality holds. FilterDDP's primal_inf is of the internal kind (the cone
# rows carry an explicit slack), so the two are compared like for like;
# ipopt_trace_posthoc.py reports both.
ipopt_trace = Tuple{Int, UInt64, Float64, Float64, Float64, Float64}[]
if central_solver == "ipopt" && get(ENV, "IPOPT_TRACE", "0") != "0"
    function ipopt_trace_callback(alg_mod::Cint, iter_count::Cint, obj_value::Float64, inf_pr::Float64,
                                  inf_du::Float64, mu::Float64, d_norm::Float64, regularization_size::Float64,
                                  alpha_du::Float64, alpha_pr::Float64, ls_trials::Cint)
        push!(ipopt_trace, (Int(iter_count), time_ns(), obj_value, inf_pr, inf_du, mu))
        return true
    end
    MOI.set(model, Ipopt.CallbackFunction(), ipopt_trace_callback)
    # Compile it now: its first call would otherwise cost about 50 ms inside the solve.
    ipopt_trace_callback(Cint(0), Cint(0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, Cint(0)); empty!(ipopt_trace)
    println("IPOPT_TRACE on")
end

ipopt_warm_trace = copy(ipopt_trace)
ipopt_warmup_s = 0.0
if central_solver == "ipopt" && get(ENV, "IPOPT_WARMUP", "0") == "full"
    set_optimizer_attribute(model, "warm_start_init_point", "no")
    warm_begin_ns = time_ns()
    optimize!(model)
    termination_status(model) == MOI.LOCALLY_SOLVED || error("Ipopt full warm-up failed")
    global ipopt_warmup_s = (time_ns() - warm_begin_ns) / 1e9
    global ipopt_warm_trace = copy(ipopt_trace)
    empty!(ipopt_trace)
    GC.gc()
end
optimize!(model)
ipopt_end_ns = time_ns()
if !isempty(ipopt_warm_trace) && !isempty(ipopt_trace)
    delta_start = abs(ipopt_warm_trace[1][3] - ipopt_trace[1][3])
    delta_start <= 1e-10 * max(1.0, abs(ipopt_warm_trace[1][3])) || error("Ipopt starting objective mismatch")
    @printf("IPOPT_WARMUP_CHECK warmup_s=%.9f initial_objective_difference=%.9e warmup_iterations=%d timed_iterations=%d\n",
            ipopt_warmup_s, delta_start, ipopt_warm_trace[end][1], ipopt_trace[end][1])
end
wall_s = time() - wall_start

status = termination_status(model)
obj = has_values(model) ? objective_value(model) : NaN
if conic_solver && has_values(model)
    # The original objective and the largest violation of each group of original
    # constraints (per unit, energies in p.u. h), computed from the returned point.
    function original_model_check(data, T, eta, lossy, gammaT, Ps, Qs, P, Q, v, ell, P_B, B, q_D, Pc, Pd)
        ni = Dict(j => k for (k, j) in enumerate(data[:Nset])); li = Dict(e => k for (k, e) in enumerate(data[:Lset]))
        bi = Dict(j => k for (k, j) in enumerate(data[:Bset])); di = Dict(j => k for (k, j) in enumerate(data[:Dset]))
        loads = Set(data[:NLset]); caps = get(data, :qC_pu, Dict{Int,Float64}()); dt = data[:delta_t_h]; base = data[:kVA_B]
        balance = 0.0; drop = 0.0; cone = 0.0; bounds = 0.0; storage = 0.0; objective = 0.0; slackcone = 0.0
        for t in 1:T
            objective += data[:LoadShapeCost][t] * base * dt * Ps[t]
            balance = max(balance, abs(Ps[t] - sum(P[li[e],t] for e in data[:L1set])), abs(Qs[t] - sum(Q[li[e],t] for e in data[:L1set])))
            bounds = max(bounds, -Ps[t])
            for j in data[:Nm1set]
                e = (data[:parent][j], j); k = li[e]; n = ni[j]
                p = -P[k,t] + data[:rdict_pu][e]*ell[k,t]; q = -Q[k,t] + data[:xdict_pu][e]*ell[k,t]
                for c in data[:children][j]; p += P[li[(j,c)],t]; q += Q[li[(j,c)],t]; end
                if j in loads; p += data[:p_L_pu][j,t]; q += data[:q_L_pu][j,t]; end
                if haskey(di, j); p -= data[:p_D_pu][j,t]; q -= q_D[di[j],t]; end
                haskey(bi, j) && (p -= P_B[bi[j],t])
                haskey(caps, j) && (q -= caps[j]*v[n,t])
                balance = max(balance, abs(p), abs(q))
            end
            for (k, e) in enumerate(data[:Lset])
                r = data[:rdict_pu][e]; x = data[:xdict_pu][e]; vi = v[ni[e[1]],t]
                drop = max(drop, abs(v[ni[e[2]],t] - vi + 2(r*P[k,t] + x*Q[k,t]) - (r^2+x^2)*ell[k,t]))
                gap = P[k,t]^2 + Q[k,t]^2 - vi*ell[k,t]
                cone = max(cone, gap); slackcone = max(slackcone, -gap)
            end
            for (n, j) in enumerate(data[:Nset])
                bounds = max(bounds, data[:Vminpu][j]^2 - v[n,t], v[n,t] - data[:Vmaxpu][j]^2)
            end
            for (n, j) in enumerate(data[:Dset])
                bounds = max(bounds, abs(q_D[n,t]) - sqrt(max(0.0, data[:S_D_R][j]^2 - data[:p_D_pu][j,t]^2)))
            end
            for (n, j) in enumerate(data[:Bset])
                before = t == 1 ? data[:B0_pu][j] : B[n,t-1]
                moved = lossy ? dt*(eta*Pc[n,t] - Pd[n,t]/eta) : -dt*P_B[n,t]
                storage = max(storage, abs(B[n,t] - before - moved), lossy ? abs(P_B[n,t] - Pd[n,t] + Pc[n,t]) : 0.0)
                bounds = max(bounds, data[:soc_min][j]*data[:B_R_pu][j] - B[n,t], B[n,t] - data[:soc_max][j]*data[:B_R_pu][j],
                             abs(P_B[n,t]) - data[:P_B_R_pu][j])
                lossy && (bounds = max(bounds, -Pc[n,t], -Pd[n,t], Pc[n,t] - data[:P_B_R_pu][j], Pd[n,t] - data[:P_B_R_pu][j]))
                objective += data[:C_B]*base^2*dt*P_B[n,t]^2
                t == T && (objective += gammaT*(B[n,T] - data[:B0_pu][j])^2)
            end
        end
        return (; objective, balance, drop, cone, bounds, storage, slackcone)
    end
    plain(x) = Array(value.(x).data)
    chk = original_model_check(data, T, eta, lossy, gammaT, value.(P_Subs), value.(Q_Subs), plain(P), plain(Q), plain(v),
                               plain(ell), plain(P_B), plain(B), plain(q_D), lossy ? plain(P_c) : nothing, lossy ? plain(P_d) : nothing)
    @printf("CONIC_RESIDUALS balance=%.3e voltage_drop=%.3e cone_violation=%.3e bounds=%.3e storage=%.3e largest=%.3e cone_slack=%.3e solver_objective=%.9f original_objective=%.9f\n",
            chk.balance, chk.drop, chk.cone, chk.bounds, chk.storage, max(chk.balance, chk.drop, chk.cone, chk.bounds, chk.storage),
            chk.slackcone, obj / objective_scale, chk.objective)
    obj = chk.objective
end
iters = try MOI.get(model, MOI.BarrierIterations()) catch; -1 end
solve_s = try solve_time(model) catch; NaN end
# elapsed_s counts from the start of Ipopt's own solve time, so that the last
# line's elapsed_s is the reported solve time (to the return of optimize!).
for (k, tns, o, ip, id, m) in ipopt_trace
    @printf("IPOPT_ITER iteration=%d elapsed_s=%.6f objective=%.12e inf_pr=%.6e inf_du=%.6e mu=%.6e\n",
            k, solve_s - (ipopt_end_ns - tns) / 1e9, o, ip, id, m)
end
@printf("%s system=%s T=%d profile=%s C_B=%.6e gamma=%.6e status=%s iterations=%d objective=%.12f solve_time_s=%.3f build_s=%.3f wall_s=%.3f variables=%d solver=%s\n",
        result_tag, system, T, isempty(ptag) ? "default" : ptag[2:end], data[:C_B], gammaT, string(status),
        iters, obj, solve_s, build_s, wall_s, num_variables(model),
        replace(try string(MOI.get(model, MOI.SolverVersion())) catch; central_solver end, ' ' => '_'))
# Peak resident memory of the whole process (model build + solve), for the
# memory-knee comparison between linear solvers.
@printf("%s_MEMORY maxrss_mib=%.1f\n", result_tag, Sys.maxrss() / 2^20)
@printf("%s_PREPROCESS_TIMING screening_s=%.9f powerflow_init_s=%.9f build_excluding_preprocessing_s=%.9f matched_physical_start=%d\n",
        result_tag, screening_s, powerflow_init_s, build_s-screening_s-powerflow_init_s,
        get(ENV, "IPOPT_MATCH_DDP_START", "0") == "1")

# IPOPT_SAVE_DISPATCH=<file>: the solution in the FilterDDP control layout
# (control_layout.jl; slacks left at zero), so that opendss_check.jl checks a
# centralized dispatch exactly as it checks a FilterDDP one. Written after the
# solve, outside every timer. Any CENTRAL_SOLVER.
if haskey(ENV, "IPOPT_SAVE_DISPATCH") && has_values(model)
    lay, nu_lay = control_layout(data)
    u_save = [zeros(nu_lay) for _ in Tset]
    for t in Tset
        ut = u_save[t]
        ut[lay.ps] = value(P_Subs[t]); ut[lay.qs] = value(Q_Subs[t])
        for (k, e) in enumerate(Lset)
            ut[lay.P[k]] = value(P[e,t]); ut[lay.Q[k]] = value(Q[e,t]); ut[lay.ell[k]] = value(ell[e,t])
        end
        for (k, j) in enumerate(Nset); ut[lay.v[k]] = value(v[j,t]); end
        for (k, j) in enumerate(Bset)
            ut[lay.pb[k]] = value(P_B[j,t])
            if lossy
                ut[lay.pc[k]] = value(P_c[j,t]); ut[lay.pd[k]] = value(P_d[j,t])
                ut[lay.drain[k]] = value(P_d[j,t])/eta - eta*value(P_c[j,t])
            end
        end
        for (k, j) in enumerate(Dset)
            qmax = sqrt(max(0.0, data[:S_D_R][j]^2 - data[:p_D_pu][j,t]^2))
            ut[lay.qnorm[k]] = qmax > 0 ? value(q_D[j,t]) / qmax : 0.0
        end
    end
    serialize(ENV["IPOPT_SAVE_DISPATCH"], Dict(:system => system, :T => T, :status => string(status),
        :iterations => iters, :objective => obj, :u => u_save, :eta_charge => eta, :eta_discharge => eta))
    println("saved_dispatch=", ENV["IPOPT_SAVE_DISPATCH"])
end

# How the batteries are used and what each objective term contributes. Printed
# after the timed solve, so it does not affect any timing.
if has_values(model)
    pb = value.(P_B); bb = value.(B)
    util = [abs(pb[j,t]) / max(data[:P_B_R_pu][j], eps()) for j in Bset, t in Tset]
    energy_term = sum(data[:LoadShapeCost][t] * pbase * dt * value(P_Subs[t]) for t in Tset)
    cb_term = sum(data[:C_B] * pbase^2 * dt * pb[j,t]^2 for j in Bset, t in Tset)
    term_term = gammaT * sum((bb[j,T] - data[:B0_pu][j])^2 for j in Bset)
    # Share of each battery's usable energy window (soc_min..soc_max of B_R)
    # that its SOC trajectory, including B0, actually spans; averaged over batteries.
    window = [begin
                  traj = vcat(data[:B0_pu][j], [bb[j,t] for t in Tset])
                  span = (data[:soc_max][j] - data[:soc_min][j]) * data[:B_R_pu][j]
                  (maximum(traj) - minimum(traj)) / max(span, eps())
              end for j in Bset]
    @printf("%s_BATTERY at_power_limit=%.3f mean_utilization=%.3f energy_window_used=%.3f throughput_pu_h=%.6e energy_term=%.6e cb_term=%.6e terminal_term=%.6e\n",
            result_tag, count(>=(0.99), util) / length(util), sum(util) / length(util),
            sum(window) / length(window), sum(abs.(pb)) * dt, energy_term, cb_term, term_term)
    if lossy
        both = [min(value(P_c[j,t]), value(P_d[j,t])) for j in Bset, t in Tset]
        lost = dt * pbase * sum(value(P_d[j,t])*(1/eta - 1) + value(P_c[j,t])*(1 - eta) for j in Bset, t in Tset)
        @printf("BATTERY_LOSSES eta=%.4g lost_kwh=%.4f charge_and_discharge_max_kw=%.3e battery_periods=%d of %d\n",
                eta, lost, maximum(both) * pbase, count(both .> 1e-3 .* [data[:P_B_R_pu][j] for j in Bset]), length(both))
    end
end

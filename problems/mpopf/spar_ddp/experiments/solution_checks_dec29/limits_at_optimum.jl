# Which limits hold with equality in saved DDP solutions, and how much of the line loss is
# fictitious because the cone relaxation is not tight. Reads finished solutions; solves nothing.
#   julia --project=<spar_ddp> limits_at_optimum.jl <spar_ddp of the package> <solution.jls>...
# A quantity is "at" a limit within TOL of its range: 0.1% and, for sensitivity, 1%; voltages
# within 1e-4 pu (the tolerance of the OpenDSS check) and 1e-3 pu.
using Serialization, Printf
P = ARGS[1]
include(joinpath(P, "examples", "power_system", "control_layout.jl"))
println("system,T,run,buses,batteries,pv,v_low_1e-4,v_low_1e-3,v_low_buses,v_low_steps,v_bus_steps,lowest_v,",
        "p_limit_0.1pct,p_limit_1pct,e_limit_0.1pct,e_limit_1pct,battery_steps,batteries_ever_limited,q_limit_0.1pct,q_limit_1pct,pv_steps,",
        "loss_kwh,fictitious_kwh,overlap_max_kw")
for file in ARGS[2:end]
    m = match(r"sol_parsim_(.+)_T(\d+)_paired_(.+)\.jls", basename(file))
    system, T = m[1], parse(Int, m[2])
    data = deserialize(joinpath(P, "results", "network_filterddp", "network_data_$(system)_T$(T)_periodic.jls"))
    sol = deserialize(file)
    u = sol[:u]; length(u) == T || error("$(basename(file)): $(length(u)) steps")
    idx, nu = control_layout(data; eta=0.95)
    length(u[1]) == nu || error("$(basename(file)): $(length(u[1])) controls, layout $nu")
    N, L, B, D = data[:Nset], data[:Lset], data[:Bset], data[:Dset]
    root = first(j for j in N if !haskey(data[:parent], j) || data[:parent][j] === nothing || data[:parent][j] == 0 || data[:parent][j] == j)
    pos = Dict(j => k for (k, j) in enumerate(N)); base = data[:kVA_B]; dt = data[:delta_t_h]
    vlow = zeros(Int, 2); lowbus = falses(length(N)); lowstep = falses(T); lowest = Inf
    plim = zeros(Int, 2); elim = zeros(Int, 2); qlim = zeros(Int, 2); ever = falses(length(B)); npv = 0
    loss = 0.0; fict = 0.0; over = 0.0; E = [Float64(data[:B0_pu][j]) for j in B]
    for t in 1:T
        x = u[t]
        for (k, j) in enumerate(N)
            j == root && continue
            vm = sqrt(x[idx.v[k]]); lowest = min(lowest, vm); s = vm - data[:Vminpu][j]
            s <= 1e-3 && (vlow[2] += 1)
            s <= 1e-4 && (vlow[1] += 1; lowbus[k] = true; lowstep[t] = true)
        end
        for (k, e) in enumerate(L)
            r = data[:rdict_pu][e]; ell = x[idx.ell[k]]; vi = x[idx.v[pos[e[1]]]]
            loss += r * ell * base * dt; fict += r * (ell - (x[idx.P[k]]^2 + x[idx.Q[k]]^2) / vi) * base * dt
        end
        for (k, j) in enumerate(B)
            R = data[:P_B_R_pu][j]; pc, pd = x[idx.pc[k]], x[idx.pd[k]]; over = max(over, min(pc, pd) * base)
            E[k] -= dt * x[idx.drain[k]]
            lo = data[:soc_min][j] * data[:B_R_pu][j]; hi = data[:soc_max][j] * data[:B_R_pu][j]
            for (i, tol) in enumerate((1e-3, 1e-2))
                a = R - max(pc, pd) <= tol * R; b = min(E[k] - lo, hi - E[k]) <= tol * (hi - lo)
                a && (plim[i] += 1); b && (elim[i] += 1)
                i == 1 && (a || b) && (ever[k] = true)
            end
        end
        for (k, j) in enumerate(D)
            data[:S_D_R][j]^2 - data[:p_D_pu][j,t]^2 > 0 || continue
            npv += 1; q = abs(x[idx.qnorm[k]])
            q >= 0.999 && (qlim[1] += 1); q >= 0.99 && (qlim[2] += 1)
        end
    end
    println(join((system, T, m[3], length(N), length(B), length(D), vlow[1], vlow[2], count(lowbus), count(lowstep), (length(N) - 1) * T,
        @sprintf("%.5f", lowest), plim[1], plim[2], elim[1], elim[2], length(B) * T, count(ever), qlim[1], qlim[2], npv,
        @sprintf("%.3f", loss), @sprintf("%.4f", fict), @sprintf("%.3e", over)), ","))
    flush(stdout)
end

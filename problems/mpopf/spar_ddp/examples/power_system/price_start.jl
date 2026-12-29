# Starting prices (FILTERDDP_PRICE_START=1 or 2), set after initialize_trajectory!.
#
# The equality multipliers start at zero otherwise. The gradient of the import cost,
# g = price * kVA_B * dt, is then the first dual error (200 at T = 24), and the first
# 8 to 15 iterations take steps of 1e-3 to 0.3 to bring it down. The import price is
# known: with no losses and no binding limit every bus has it. So, in the order of the
# rows of build_model (stage Lagrangian l + phi' c - zl' u + zu' u):
#   real-power balance   phi = -g at the root (P_Subs), g at every other bus
#   cone                 phi = r g / v, the worth of the line's losses, and the same
#                        for the multiplier of its slack (at least 1, the default)
#   battery rows         phi = g for P_B = P_d - P_c, -g for w = P_d/eta - eta P_c
# 2: also a cone slack no larger than mu / zl. The default 0.01 is far too large on a
# service transformer's high impedance: (r^2 + x^2) ell is 2.7 pu on med3980.
# 3: 1, and the multipliers of the batteries' bounds (P_c, P_d, stored energy) at
# mu / slack instead of 1 (Ipopt's bound_mult_init_method=mu-based); a rating of 0.01 pu
# leaves slacks where the barrier's own value is in the hundreds. Meant with
# BATTERY_START=0.45, which starts P_c and P_d near the middle of their range.
# 4: 2 and 3.
function price_start!(solver, data, idx, level::Int)
    buses, lines = data[:Nset], data[:Lset]
    nb, nl = length(buses), length(lines)
    nx, lossy = length(data[:Bset]), !isempty(idx.pc)
    buspos = Dict(j => k for (k, j) in enumerate(buses))
    mu = solver.options.μ_init
    for t in eachindex(solver.nominal)
        g = data[:LoadShapeCost][t] * data[:kVA_B] * data[:delta_t_h]
        e = solver.nominal[t]
        phi, zl, u = e.ϕ, e.zl, e.u
        phi[1] = -g
        phi[2:nb] .= g
        cone = 2nb + nl
        for (k, (i, j)) in enumerate(lines)
            v = u[idx.v[buspos[i]]]
            w = data[:rdict_pu][(i, j)] * g / v
            phi[cone + k] = w
            zl[idx.soc_slack[k]] = max(1.0, w)
            if level in (2, 4)
                s = min(u[idx.soc_slack[k]], mu / zl[idx.soc_slack[k]])
                u[idx.soc_slack[k]] = s
                u[idx.ell[k]] = (u[idx.P[k]]^2 + u[idx.Q[k]]^2 + s) / v
            end
        end
        if lossy
            r0 = cone + nl + 1 + nx                 # after the root voltage and the energy rows
            phi[r0+1:r0+nx] .= g
            phi[r0+nx+1:r0+2nx] .= -g
        end
        if level >= 3
            cl = solver.ocp.control_limits
            for k in Iterators.flatten((idx.pc, idx.pd, idx.energy_slack))
                cl.maskl[k] && (zl[k] = mu / (u[k] - cl.l[k]))
                cl.masku[k] && (e.zu[k] = mu / (cl.u[k] - u[k]))
            end
        end
    end
end

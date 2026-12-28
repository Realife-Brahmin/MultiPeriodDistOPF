# Position of every stage variable in the FilterDDP control vector. Shared by
# the FilterDDP driver, the Ipopt driver (when it saves its solution in the
# same layout) and the OpenDSS check, so that none of them can drift.
#
# Battery losses: BATTERY_EFFICIENCY = eta, the same each way (default 1, no
# losses; the decks specify 0.95). With eta < 1 a battery has a charging power
# P_c and a discharging power P_d, both in [0, P_B_R], and
#     P_B = P_d - P_c                  net power into the network     (idx.pb)
#     w   = P_d / eta - eta * P_c      power drawn from the storage   (idx.drain)
#     B^t = B^{t-1} - dt * w.
# Charging and discharging at once is not forbidden (that would not be convex);
# it wastes energy, and the solution is checked for it (battery_overlap).
# The controls w, P_c, P_d come after the lossless ones, so idx.pb is the net
# power in either layout. Whatever concerns stored energy reads idx.drain, which
# is idx.pb itself for a lossless battery.
battery_efficiency() = parse(Float64, get(ENV, "BATTERY_EFFICIENCY", "1.0"))

# Starting point of a lossy battery: a small power each way that leaves the
# stored energy where it is (w = 0). Fraction of the rating: BATTERY_START.
function battery_start(rating, eta)
    pd = parse(Float64, get(ENV, "BATTERY_START", "0.01")) * rating
    return (pc=pd / eta^2, pd=pd)
end

# Charging and discharging in the same period: the largest min(P_c, P_d) (p.u.)
# and the number of battery-periods where it exceeds 0.1% of the rating.
function battery_overlap(data, idx, us)
    isempty(idx.pc) && return (worst=0.0, count=0)
    both = [min(u[idx.pc[b]], u[idx.pd[b]]) for u in us, b in eachindex(idx.pc)]
    rating = [data[:P_B_R_pu][j] for j in data[:Bset]]
    return (worst=maximum(both), count=count(both .> 1e-3 .* rating'))
end

function control_layout(data; eta=battery_efficiency())
    0 < eta <= 1 || error("battery efficiency must be in (0, 1], got $eta")
    N, L, B, D = length(data[:Nset]), length(data[:Lset]),
                  length(data[:Bset]), length(data[:Dset])
    k = 0
    take(n) = (r = (k+1):(k+n); k += n; r)
    idx = (ps=first(take(1)), qs=first(take(1)), P=take(L), Q=take(L),
           v=take(N), ell=take(L), pb=take(B), qnorm=take(D),
           soc_slack=take(L), energy_slack=take(B))
    lossy = eta < 1
    idx = merge(idx, (drain=lossy ? take(B) : idx.pb, pc=lossy ? take(B) : (1:0), pd=lossy ? take(B) : (1:0)))
    return idx, k
end

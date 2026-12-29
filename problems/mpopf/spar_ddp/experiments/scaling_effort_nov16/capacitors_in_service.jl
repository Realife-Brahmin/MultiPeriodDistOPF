# Which of a deck's fixed capacitor banks stay in service, by the original's own voltage control (SMART-DS:
# CapControl Type=voltage, off above 125 V on a 120 V base). Idle day (batteries idle, PV at unity power factor):
# in each area below the stiff source (areas do not affect each other), while some bank's bus passes vmax in any
# period, the bank with the highest voltage is opened, one at a time.
#   julia -t 6 --project=problems/mpopf/spar_ddp capacitors_in_service.jl <examples/power_system> <network_data.jls> [vmax=1.0417]
using Serialization, Printf
include(joinpath(ARGS[1], "loadflow_start.jl"))
function main(data, vmax)
    T = size(data[:p_L_pu], 2); q = copy(data[:qC_pu]); ns = collect(data[:Nset]); n0, all0 = length(q), sum(values(q))
    pos = Dict(j => k for (k, j) in enumerate(ns)); root = data[:substationBus]; parent = data[:parent]
    area(j) = (while parent[j] != root; j = parent[j]; end; j)
    for round in 1:100
        data[:qC_pu] = q; hi = zeros(length(ns), T); lo = zeros(length(ns), T)
        Threads.@threads for t in 1:T
            v = sqrt.(loadflow_sweep(data, t)[1]); hi[:, t] = v; lo[:, t] = v
        end
        top = vec(maximum(hi; dims = 2)); worst = Dict{Int,Int}()
        for j in keys(q)
            top[pos[j]] > vmax || continue
            a = area(j); (haskey(worst, a) && top[pos[worst[a]]] >= top[pos[j]]) || (worst[a] = j)
        end
        @printf("round %d: %d banks in service, %d areas with a bank above %.4f; idle day lowest %.4f highest %.4f pu\n",
                round, length(q), length(worst), vmax, minimum(lo), maximum(top)); flush(stdout)
        if isempty(worst)
            @printf("IN_SERVICE %d of %d banks, %.0f %% of the kvar\nKEEP %s\n", length(q), n0, 100sum(values(q); init = 0.0) / all0,
                    join(sort([data[:busName][j] for j in keys(q)]), ' '))
            return
        end
        foreach(j -> delete!(q, j), values(worst))
    end
end
main(deserialize(ARGS[2]), length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 125 / 120)

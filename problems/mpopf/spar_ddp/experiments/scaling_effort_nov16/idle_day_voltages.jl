# voltages of the idle power flow (batteries idle, PV at unity power factor) over the day, and with capacitors scaled
using Serialization, Printf
include(joinpath(ARGS[1], "loadflow_start.jl"))
for f in ARGS[2:end]
    data = deserialize(f); T = size(data[:p_L_pu], 2); q0 = copy(get(data, :qC_pu, Dict{Int,Float64}()))
    for s in (isempty(q0) ? (1.0,) : (1.0, 0.5, 0.0))
        data[:qC_pu] = Dict(k => s * v for (k, v) in q0)
        lo = fill(NaN, T); hi = fill(NaN, T); n = 0
        for t in 1:T
            try v, _, _, _, k = loadflow_sweep(data, t); lo[t], hi[t] = sqrt.(extrema(v)); n = max(n, k) catch e; println(sprint(showerror, e)) end
        end
        @printf("%-46s capacitors x%.1f: lowest %.4f (hour %d) highest %.4f (hour %d), sweeps %d, %d buses %d batteries %d PV\n", basename(f), s, minimum(lo), argmin(lo), maximum(hi), argmax(hi), n, length(data[:Nset]), length(data[:Bset]), length(data[:Dset]))
    end
end

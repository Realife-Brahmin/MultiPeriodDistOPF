# Starting point from a power flow (FILTERDDP_LOADFLOW_START=1 in the FilterDDP
# driver, IPOPT_LOADFLOW_START=1 in centralized_ipopt_matched.jl).
#
# The default start is flat: every voltage 1.0, every flow 0, every ell 1e-3.
# From there the solver first has to find the power flow itself, through the
# barrier and the filter (on large10k: about 70 of 100 iterations at steps of
# 0.03 or less; the substation import alone has to grow from 1 to several
# hundred p.u.). That part needs no optimisation: with the batteries idle and
# the DERs at zero reactive power, the network state of each period is one
# backward/forward sweep on the tree.
#
# The sweep solves the branch-flow equations of the driver exactly:
#   backward  P_recv = subtree load, ell = (P_recv^2 + Q_recv^2) / v_j,
#             P = P_recv + r ell,  Q = Q_recv + x ell
#   forward   v_j = v_i - 2 (r P + x Q) + (r^2 + x^2) ell
# and is repeated until the voltages stop changing.

# The feeder as plain arrays, one entry per line in sweep order (parents before children),
# read once from the data's dictionaries. Looking every bus up in them during the sweeps
# took 23 s on med3980 and 101 s on P34U at T=288; the arithmetic and its order are the same.
struct LoadflowNet
    root::Int                       # position of the substation bus in data[:Nset]
    from::Vector{Int}               # positions of the line's two buses in data[:Nset]
    to::Vector{Int}
    line::Vector{Int}               # the line's position in data[:Lset]
    kids::Vector{Int}               # lines below `to`, as positions in data[:Lset]:
    kidptr::Vector{Int}             #   entries kidptr[i]:kidptr[i+1]-1 belong to entry i
    r::Vector{Float64}
    x::Vector{Float64}
    qC::Vector{Float64}             # fixed capacitor at `to` (0 without one)
    pL::Matrix{Float64}             # load and PV at `to`, by entry and period
    qL::Matrix{Float64}
    pD::Matrix{Float64}
    linefrom::Vector{Int}           # sending bus of every line, in data[:Lset] order
    feeders::Vector{Int}            # lines leaving the substation, data[:L1set]
end

function LoadflowNet(data)
    buses, lines = data[:Nset], data[:Lset]
    root, children, parent = data[:substationBus], data[:children], data[:parent]
    buspos = Dict{Int,Int}(j => k for (k, j) in enumerate(buses))
    linepos = Dict{Tuple{Int,Int},Int}(e => k for (k, e) in enumerate(lines))
    order = Int[]                                   # parents before children
    stack = Int[root]
    while !isempty(stack)
        k = pop!(stack); push!(order, k)
        append!(stack, children[k])
    end
    popfirst!(order)                                # the root has no line above it
    NL, D = Set{Int}(data[:NLset]), Set{Int}(data[:Dset])
    qC = get(data, :qC_pu, Dict{Int,Float64}())
    T = size(data[:p_L_pu], 2); m = length(order)
    pL = zeros(m, T); qL = zeros(m, T); pD = zeros(m, T)
    kids = Int[]; kidptr = Int[1]
    for (i, k) in enumerate(order)
        if k in NL
            for t in 1:T; pL[i,t] = data[:p_L_pu][k,t]; qL[i,t] = data[:q_L_pu][k,t]; end
        end
        if k in D
            for t in 1:T; pD[i,t] = data[:p_D_pu][k,t]; end
        end
        for c in children[k]; push!(kids, linepos[(k, c)]); end
        push!(kidptr, length(kids) + 1)
    end
    above = [(parent[k], k) for k in order]
    return LoadflowNet(buspos[root], [buspos[e[1]] for e in above], [buspos[e[2]] for e in above],
                       [linepos[e] for e in above], kids, kidptr,
                       [data[:rdict_pu][e] for e in above], [data[:xdict_pu][e] for e in above],
                       [get(qC, k, 0.0) for k in order], pL, qL, pD,
                       [buspos[e[1]] for e in lines], [linepos[e] for e in data[:L1set]])
end

const LOADFLOW_NET = Ref{Any}(nothing)              # (data, its arrays), built on first use
function loadflow_net(data)
    c = LOADFLOW_NET[]
    (c === nothing || c[1] !== data) && (c = LOADFLOW_NET[] = (data, LoadflowNet(data)))
    return c[2]::LoadflowNet
end

# Network state of period t with idle batteries and zero DER reactive power:
# v in data[:Nset] order; P, Q, ell in data[:Lset] order; and the sweep count.
loadflow_sweep(data, t::Int; sweeps::Int=50) = loadflow_sweep(loadflow_net(data), t; sweeps=sweeps)
function loadflow_sweep(net::LoadflowNet, t::Int; sweeps::Int=50)
    nl = length(net.line)
    v = fill(1.05^2, nl + 1)
    P = zeros(nl); Q = zeros(nl); ell = zeros(nl)
    change = Inf; n = 0
    while n < sweeps && change > 1e-13
        n += 1
        for i in nl:-1:1
            le = net.line[i]; vj = v[net.to[i]]
            pr = net.pL[i,t] - net.pD[i,t]
            qr = net.qL[i,t]
            net.qC[i] == 0 || (qr -= net.qC[i] * vj)           # fixed capacitor, at this sweep's voltage
            for m in net.kidptr[i]:net.kidptr[i+1]-1
                pr += P[net.kids[m]]; qr += Q[net.kids[m]]
            end
            ell[le] = (pr^2 + qr^2) / vj
            P[le] = pr + net.r[i] * ell[le]
            Q[le] = qr + net.x[i] * ell[le]
        end
        change = 0.0
        for i in 1:nl
            le = net.line[i]; r = net.r[i]; x = net.x[i]
            vn = v[net.from[i]] - 2(r * P[le] + x * Q[le]) + (r^2 + x^2) * ell[le]
            change = max(change, abs(vn - v[net.to[i]]))
            v[net.to[i]] = vn
        end
    end
    change <= 1e-8 || error("power-flow sweep did not converge at period $t (change $change)")
    return v, P, Q, ell, n
end

# The same state with ell raised as the FilterDDP start has it (below).
function loadflow_initial_values(data, t::Int; soc_slack::Float64=0.01, sweeps::Int=50)
    net = loadflow_net(data)
    v, P, Q, ell, n = loadflow_sweep(net, t; sweeps=sweeps)
    for le in eachindex(ell)
        ell[le] = (P[le]^2 + Q[le]^2 + soc_slack) / v[net.linefrom[le]]
    end
    return v, P, Q, ell, n
end

# Fill the FilterDDP control vector of period t. `soc_slack` is the solver's
# own interior push for a variable bounded below by zero (kappa_1 = 0.01), and
# ell is raised to keep the SOC row satisfied with that slack.
function loadflow_start!(u::AbstractVector, data, idx, t::Int; soc_slack::Float64=0.01, sweeps::Int=50)
    net = loadflow_net(data)
    v, P, Q, ell, n = loadflow_initial_values(data, t; soc_slack=soc_slack, sweeps=sweeps)
    for le in eachindex(P)
        u[idx.P[le]] = P[le]; u[idx.Q[le]] = Q[le]
        u[idx.soc_slack[le]] = soc_slack
        u[idx.ell[le]] = ell[le]
    end
    u[idx.v] .= v
    u[idx.ps] = sum(P[le] for le in net.feeders)
    u[idx.qs] = sum(Q[le] for le in net.feeders)
    return n
end

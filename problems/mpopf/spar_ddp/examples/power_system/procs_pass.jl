# One process per period: the pairwise backward pass of paired_pass.jl and the
# forward pass of threaded_pass.jl with every period in a Julia process of its
# own, on one machine.
#
# The one-worker-per-period figures so far are a count taken from a sequential
# run (FILTERDDP_PAIRED_SWEEP=count), and the threaded pass shares one heap, so
# a collection stops every period. Here a period has its own memory and its own
# collector, and the pass is timed by a clock.
#
#   coordinator (process 1): the solver's loop, the filter and the barrier
#       update, as in any other run. It holds no stage data and does no stage
#       work; it sends each period the scalars of the pass and adds up what
#       comes back.
#   worker of period t: builds that period's model only, keeps its trajectory
#       element, its factors and its stored policy, and runs steps 1 and 3 of
#       the pass, its combinations in the rounds, and its part of the forward
#       pass. The routines are those of threaded_pass.jl and paired_pass.jl.
#
# What passes between processes:
#   - the stages' functions G_t (three n_B x n_B blocks and two vectors each)
#     live in shared memory, one segment per period, mapped by every process.
#     A combination reads its right operand there and writes over its left
#     operand, as with FILTERDDP_PAIRED_INPLACE=1; in a round the left operands
#     are distinct and none of them is a right operand. One machine only.
#   - step 1 returns the stage's scalars and two n_B vectors (for the multiplier
#     recursion of the dual residual, done by the coordinator); step 3 receives
#     one n_B vector and returns scalars.
#   - forward pass: the battery states of all periods come from a chain of
#     T-1 messages of n_B numbers (the recursion of threaded_affine_directions,
#     one hop per period), then every period computes its directions and ratio
#     test at once, and every trial point at once. Only scalars come back.
#   - the trajectory itself comes back once, when the solve stops.
#
# Differences from the counted run:
#   - no factor reuse after a barrier update (FILTERDDP_REUSE_BARRIER): that
#     pass is sequential by construction, and here a full pass at the new
#     barrier parameter is one parallel pass. Same linear systems.
#   - the states of the forward pass come from the recursion, as in the
#     threaded pass, so the iterates agree with the sequential run's to
#     rounding, not bit for bit.
#
# A failed stage (a configuration outside what _tp_pre supports, a failed
# factorization, a non-finite number) stops the solve with status 1: the
# coordinator has no trajectory to fall back on.
#
# Fewer workers than periods (FILTERDDP_PROCS_WORKERS): a worker then owns
# several periods and does them one after another.

using Distributed
using SharedArrays

isdefined(@__MODULE__, :paired_backward_pass!) || include(joinpath(@__DIR__, "paired_pass.jl"))
isempty(get(ENV,"FILTERDDP_VALUE_GROUPING","")) || include(joinpath(@__DIR__,"value_group_diagnostic.jl"))
isempty(get(ENV,"FILTERDDP_FROZEN_CAPTURE_DIR","")) || include(joinpath(@__DIR__,"frozen_value_capture.jl"))

# ------------------------------------------------------------------ worker --

mutable struct ProcsWorker
    solver::Any
    ocp::Any
    data::Any
    idx::Any
    nx::Int
    nu::Int
    nc::Int
    S::Dict{Int, Any}            # phase-1 record of each owned period
    dir::Dict{Int, Any}          # directions of each owned period
    shared::Vector{Any}          # keeps the shared segments mapped
    own::Vector{Int}             # the periods of this worker
end
const _PW = Ref{Any}(nothing)

_pw_gc() = Base.gc_num().total_time / 1e9

# FILTERDDP_PROCS_GC=pass: a worker collects once a pass, at the start of the
# pass, and at no other time. At that moment everything the pass before made
# (its stage record, factors, policy and directions) is of no further use and
# is dropped first; none of it has been through a collection, so one
# incremental collection takes all of it back and nothing is promoted to the
# old generation, which is what the periodic full sweeps are for. All workers
# do this at the same moment, so the pass waits once for the slowest of them.
# Default (auto): Julia's collector decides, in every worker for itself; a pass
# then waits for whichever worker happens to be collecting.
#
# Between two starts the collector is off, so a worker holds everything one
# pass allocates. That is why the mode begins only when the warm-up solve has
# ended (straight away without a warm-up): the first passes of a process
# compile, and what compilation allocates is far more than a pass's own
# (24 workers of ieee123 T=24 went past 60 GB in the warm-up and the job was
# killed, where the timed solve needs under 1 GB a worker).
const _PW_PASSGC = Ref(false)         # in force now
const _PW_PASSGC_WANT = Ref(false)    # asked for

function procs_worker_setup(system::String, T::Int, own::Vector{Int}, shared::Vector, sums::Vector=Any[])
    BLAS.set_num_threads(1); _BLAS_DEFAULT[] = 1
    _PP_RIGHT[] = get(ENV, "FILTERDDP_PAIRED_RIGHT", "0") != "0"
    ENV["FILTERDDP_PAIRED_INPLACE"] = "1"
    t0 = time()
    ptag = haskey(ENV, "REDUCED_PROFILE") ? "_" * ENV["REDUCED_PROFILE"] : ""
    data = deserialize(joinpath(REPO, "problems", "mpopf", "spar_ddp", "results", "network_filterddp",
                                "network_data_$(system)_T$(T)$(ptag).jls"))
    haskey(ENV, "REDUCED_CB") && (data[:C_B] = battery_cb(system, ENV["REDUCED_CB"]))
    gammaT = terminal_soc_soft() ? gamma_terminal(system) : 0.0
    built = redirect_stdout(devnull) do
        build_model(data; gamma=gammaT, stages=own)
    end
    ocp, idx = built[1], built[2]
    if get(ENV, "FILTERDDP_SCREEN_ABLATION_ORIGINAL_BOUNDS", "0") == "1"
        redirect_stdout(devnull) do
            install_original_primal_hook(data, idx)
        end
    end
    solver = Solver(ocp; options=Options{Float64}())
    nx, nu, nc = typeof(solver).parameters[2], typeof(solver).parameters[3], typeof(solver).parameters[4]
    # storage of the periods of other workers: not needed here
    none = SPARDDP.TrajectoryElement{Float64, nx, nu, nc}(Float64[], Float64[], Float64[], Float64[], Float64[])
    for t in 1:T
        t in own && continue
        solver.nominal[t] = none; solver.current[t] = none
        r = solver.update[t]
        r.α = Float64[]; r.ψ = Float64[]; r.χl = Float64[]; r.χu = Float64[]; r.Σ_L = Float64[]; r.Σ_U = Float64[]
    end
    # every period's function, in the shared segments
    n = nx
    empty!(_PP_SLOTS); empty!(_PP_WORK)
    if bv_install!(data, T, shared; quiet=own[1] != 1)
        push!(_PP_WORK, PairWork(0))                # feeder blocks: block_value.jl keeps the slots
    else
        for t in 1:T
            p = pointer(sdata(shared[t]))
            blk = i -> unsafe_wrap(Array, p + (i - 1) * n * n * sizeof(Float64), (n, n))
            vec = i -> unsafe_wrap(Array, p + (3n * n + (i - 1) * n) * sizeof(Float64), (n,))
            push!(_PP_SLOTS, PintElem(blk(1), blk(2), blk(3), vec(1), vec(2)))
        end
        push!(_PP_WORK, PairWork(n))
        _PP_END[] = PintVal(zeros(n, n), zeros(n))
        empty!(_PC_SUM)
        for a in sums; push!(_PC_SUM, _pc_wrap(a, n)); end
    end
    _TP_LAYOUT[] = nothing
    _TP_LAST_DIAG[] = nothing
    _PW[] = ProcsWorker(solver, ocp, data, idx, nx, nu, nc, Dict{Int, Any}(), Dict{Int, Any}(), vcat(collect(Any, shared), collect(Any, sums)), copy(own))
    isempty(get(ENV,"FILTERDDP_VALUE_GROUPING","")) || vg_install(data)
    _PW_PASSGC_WANT[] = get(ENV, "FILTERDDP_PROCS_GC", "auto") == "pass"
    _PW_PASSGC[] = false
    if _PW_PASSGC_WANT[] && get(ENV, "FILTERDDP_WARMUP", "0") == "0"
        GC.gc(); GC.enable(false); _PW_PASSGC[] = true
    end
    return (setup_s=time() - t0, rss_mib=Sys.maxrss() / 2^20)
end

# A full collection, after the warm-up solve; FILTERDDP_PROCS_GC=pass begins here.
function pw_full_gc()
    W = _PW[]
    empty!(W.S); empty!(W.dir)                     # the finished solve's last pass
    for t in W.own; W.solver.update[t].factor_policy = nothing; end
    GC.enable(true); GC.gc()
    if _PW_PASSGC_WANT[]
        GC.enable(false); _PW_PASSGC[] = true
    end
    return nothing
end

# The start of a pass on this worker. advance: the last trial point was
# accepted and becomes the nominal one. The two trajectory elements of a period
# are kept and exchanged, and a trial point is written into the one not in use,
# so an accepted step leaves no garbage.
function pw_pass_start(advance::Bool)
    W = _PW[]; s = W.solver
    t0 = time_ns(); g0 = _pw_gc()
    if advance
        for t in W.own; s.nominal[t], s.current[t] = s.current[t], s.nominal[t]; end
    end
    if _PW_PASSGC[]
        empty!(W.S); empty!(W.dir)
        for t in W.own; s.update[t].factor_policy = nothing; end
        GC.enable(true); GC.gc(false); GC.enable(false)
    end
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# Step 1 of period t. elem: the period's trajectory element at the start of a solve.
function pw_step1(t::Int, k::Int, μ::Float64, elem)
    W = _PW[]; s = W.solver
    t0 = time_ns(); g0 = _pw_gc()
    isnothing(elem) || (s.nominal[t] = elem)
    S = _tp_pre(s, W.ocp, s.nominal, t, k, μ, false, W.nx, W.nu, W.nc, W.data, W.idx, true)
    isnothing(S) && return nothing
    isnothing(_pp_elem(S, t, W.nx)) && return nothing
    W.S[t] = S
    isempty(get(ENV,"FILTERDDP_FROZEN_CAPTURE_DIR","")) || fc_cache_stage(t,S,W)
    original_max = get(ENV, "FILTERDDP_SCREEN_ABLATION_ORIGINAL_BOUNDS", "0") == "1" ?
        SPARDDP.PRIMAL_ORIGINAL_HOOK[](t, S.x, S.u, S.c) : NaN
    return (lval=S.lval, c1=S.c1, cinf=S.cinf, logsum=S.logsum, cs0=S.cs0, csμ=S.csμ, cϕ=S.cϕ,
            original_max=original_max,
            lx=Vector{Float64}(S.lx), cxϕ=Vector{Float64}(S.cxϕ),
            el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# FILTERDDP_PROCS_LEND=n: a round of k combinations keeps only k of the P workers
# busy (about half of them), so each combination may use the cores of the idle
# ones: (P + 1) / k BLAS threads, at most n. No core is used that a worker or the
# coordinator does not already hold. Default 1: one thread each.
_procs_lend(P::Int, k::Int) = clamp((P + 1) ÷ k, 1, max(1, parse(Int, get(ENV, "FILTERDDP_PROCS_LEND", "1"))))
function _pw_threads(f, nt::Int)
    nt <= 1 && return f()
    BLAS.set_num_threads(nt)
    try
        return f()
    finally
        BLAS.set_num_threads(1)
    end
end
pw_combine(t::Int, mid::Int, yval::Bool, last::Bool, nt::Int) = _pw_threads(() -> pw_combine(t, mid, yval, last), nt)
pw_sum_combine(c::Int, mid::Int, yval::Bool, last::Bool, nt::Int) = _pw_threads(() -> pw_sum_combine(c, mid, yval, last), nt)

# One combination: period t's function with the one that starts at period mid
# (yval: that one is already a value function; last: it is the zero value
# function after the last period).
function pw_combine(t::Int, mid::Int, yval::Bool, last::Bool)
    t0 = time_ns(); g0 = _pw_gc()
    if _BV_ACTIVE[]
        x = _BV_SLOTS[t]::BVElem
        y = last ? _BV_END[]::BVVal : yval ? BVVal((_BV_SLOTS[mid]::BVElem).val) : _BV_SLOTS[mid]::BVElem
        _pp_combine!(x, y, _PP_WORK[1])
        return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
    end
    x = _PP_SLOTS[t]
    if get(ENV,"FILTERDDP_VALUE_GROUPING","") in ("root","chunks16")
        y=last ? _PP_END[] : yval ? PintVal(_PP_SLOTS[mid].Maa,_PP_SLOTS[mid].ma) : _PP_SLOTS[mid]
        vg_combine!(x,y)
        return (el=(time_ns()-t0)/1e9,gc=_pw_gc()-g0)
    end
    if last
        _pp_merge!(x, _PP_END[], _PP_WORK[1])
    elseif yval
        _pp_merge!(x, PintVal(_PP_SLOTS[mid].Maa, _PP_SLOTS[mid].ma), _PP_WORK[1])
    else
        _pp_merge!(x, _PP_SLOTS[mid], _PP_WORK[1])
    end
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# Step 3 of period t, with the value function of period t+1 (in its segment).
function pw_step3(t::Int, μ::Float64, λ::Vector{Float64}, last::Bool, upper::Bool=false)
    W = _PW[]; s = W.solver
    t0 = time_ns(); g0 = _pw_gc()
    S = W.S[t]
    if _BV_ACTIVE[]
        R = _pp_solve(S, last ? _BV_END[]::BVVal : BVVal((_BV_SLOTS[t+1]::BVElem).val))
    else
        Vn = last ? _PP_END[] : PintVal(_PP_SLOTS[t+1].Maa, _PP_SLOTS[t+1].ma)
        upper && !last && LinearAlgebra.copytri!(Vn.V, 'U')     # closed one by one; this period is its only reader
        R = _pp_solve(S, Vn.v, Vn.V)
    end
    isnothing(R) && return nothing
    P = _tp_post(s, S, R, t, μ, λ, W.nx, W.nu, W.nc, false, true, W.ocp.control_limits)
    isnothing(P) && return nothing
    return (dual=P.dual, zl_sum=P.zl_sum, zu_sum=P.zu_sum, ϕ1=P.ϕ1, e1=P.e1, e2=P.e2,
            el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# FILTERDDP_PROCS_CHUNKED=1 (dense value functions, more periods than workers):
# the backward scan in chunks of consecutive periods instead of the pairwise
# rounds over all periods. With P workers the rounds do about (T/2) log2(T)
# full combinations a pass, so once T is well above P each worker does several
# in sequence in every round (about 30 deep at T=288 on 63 workers). Here
#   1. each worker combines its chunk's T/P functions into one (T/P - 1 full
#      combinations, in a summary segment of its own; the periods' own
#      functions are kept);
#   2. the pairwise rounds run over the P summaries (log2(P) rounds);
#   3. each worker closes its chunk's periods from the last to the first with
#      the value function after the chunk (T/P closing combinations).
# About 2T/P + log2(P) combinations deep instead of about (T/P) log2(T); the
# same functions, combined in another order, so the iterates agree to rounding.
_procs_chunked() = get(ENV, "FILTERDDP_PROCS_CHUNKED", "0") != "0"
const _PC_SUM = PintElem[]                    # the chunk summaries (shared segments)

function _pc_wrap(a, n::Int)
    p = pointer(sdata(a))
    blk = i -> unsafe_wrap(Array, p + (i - 1) * n * n * sizeof(Float64), (n, n))
    vec = i -> unsafe_wrap(Array, p + (3n * n + (i - 1) * n) * sizeof(Float64), (n,))
    return PintElem(blk(1), blk(2), blk(3), vec(1), vec(2))
end

# 1. summary c = G_a (+) G_a+1 (+) ... (+) G_b, left to right, written in its segment
function pw_chunk_reduce(c::Int, a::Int, b::Int)
    t0 = time_ns(); g0 = _pw_gc()
    S = _PC_SUM[c]; G = _PP_SLOTS[a]
    copyto!(S.Maa, G.Maa); copyto!(S.Mab, G.Mab); copyto!(S.Mbb, G.Mbb); copyto!(S.ma, G.ma); copyto!(S.mb, G.mb)
    for t in a+1:b
        _pp_merge!(S, _PP_SLOTS[t], _PP_WORK[1])
    end
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end
# 2. one combination of the rounds over the summaries (pw_combine on _PC_SUM)
function pw_sum_combine(c::Int, mid::Int, yval::Bool, last::Bool)
    t0 = time_ns(); g0 = _pw_gc()
    x = _PC_SUM[c]
    if last
        _pp_merge!(x, _PP_END[], _PP_WORK[1])
    elseif yval
        _pp_merge!(x, PintVal(_PC_SUM[mid].Maa, _PC_SUM[mid].ma), _PP_WORK[1])
    else
        _pp_merge!(x, _PC_SUM[mid], _PP_WORK[1])
    end
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end
# 3. the chunk's periods closed from the last to the first; afterwards slot t
# holds the value function before period t, as after the rounds
function pw_chunk_close(c::Int, a::Int, b::Int, nchunks::Int)
    t0 = time_ns(); g0 = _pw_gc()
    y = c == nchunks ? _PP_END[] : PintVal(_PC_SUM[c+1].Maa, _PC_SUM[c+1].ma)
    for t in b:-1:a
        y = _pp_merge!(_PP_SLOTS[t], y, _PP_WORK[1])
    end
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# FILTERDDP_PROCS_ONEBYONE=1 (dense value functions): no merges at all. One worker
# closes the periods from the last to the first (the ordinary recursion), with
# the BLAS threads of the other workers' cores, which have nothing to do between
# steps 1 and 3: one thread for every 32 batteries, at most P + 1
# (FILTERDDP_PROCS_ONEBYONE_THREADS sets another number).
# FILTERDDP_PROCS_ONEBYONE=auto: every solve takes the merges in its first pass,
# this in its second, and from the third on whichever was faster.
# A closing is about 2.33 n_B^3 operations against 6.33 for a merge, and T of
# them replace the rounds' (T/2) log2(T) merges and more; but only the matrix
# algebra inside a closing runs in parallel. So what is left in sequence is kept
# small: the triangular solve works in G_t's own Mab (not read again this pass),
# only upper triangles are formed, and step 3 of period t, on its own worker,
# fills in the lower triangle of the one value function it reads.
# Same recursion, other order of operations: iterates agree to rounding.
_procs_onebyone() = get(ENV, "FILTERDDP_PROCS_ONEBYONE", "0")                  # "0", "1" or "auto"
_procs_onebyone_threads(P::Int, n::Int) = clamp(parse(Int, get(ENV, "FILTERDDP_PROCS_ONEBYONE_THREADS", string(n ÷ 32))), 1, P + 1)

# x closed with the value function y, only y's upper triangle being valid; on
# return x.Maa (upper triangle) and x.ma are the value function before x.
function _pp_close_upper!(x::PintElem, y::PintVal, K::Matrix{Float64}, g::Vector{Float64})
    n = length(g); V = y.V
    BLAS.blascopy!(n * n, x.Mbb, 1, K, 1); BLAS.axpy!(n * n, 1.0, V, 1, K, 1)      # threaded; K's lower triangle is not used
    g .= x.mb .+ y.v
    _, info = LAPACK.potrf!('U', K)
    if info != 0
        r = pint_combine(x, PintVal(Matrix(Symmetric(V, :U)), copy(y.v)))      # the merges' fallback
        copyto!(x.Maa, r.V); copyto!(x.ma, r.v)
        return PintVal(x.Maa, x.ma)
    end
    BLAS.trsm!('R', 'U', 'N', 'N', 1.0, K, x.Mab)
    BLAS.trsv!('U', 'T', 'N', K, g)
    BLAS.syrk!('U', 'N', -1.0, x.Mab, 1.0, x.Maa)
    BLAS.gemv!('N', -1.0, x.Mab, g, 1.0, x.ma)
    return PintVal(x.Maa, x.ma)
end
function pw_onebyone(N::Int, nt::Int)
    t0 = time_ns(); g0 = _pw_gc()
    w = _PP_WORK[1]
    _pw_threads(nt) do
        y = _PP_END[]
        for t in N:-1:1; y = _pp_close_upper!(_PP_SLOTS[t], y, w.K, w.g); end
    end
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# Feeder blocks small enough to recur from the last period to the first: the
# whole recursion on this worker, reading every period's slot in shared memory.
function pw_bv_sweep(N::Int, part::Int, parts::Int)
    t0 = time_ns(); g0 = _pw_gc()
    bv_sweep!(N, part, parts)
    return (el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end
# 0: not swept; otherwise the number of feeder blocks
pw_bv_sweep_here() = (_BV_ACTIVE[] && !isnothing(_BV_LAYOUT[]) && bv_sweep_here()) ? bv_blocks() : 0

# The state after period t from the state before it, by the battery rows of the
# feedback (the recursion of threaded_affine_directions).
function pw_state_step(t::Int, x::Vector{Float64})
    W = _PW[]; s = W.solver
    nom = s.nominal[t]; rule = s.update[t]; pol = rule.factor_policy
    (isnothing(pol) || isempty(pol.βB)) && error("period $t has no stored battery rows")
    rows = pol.active_rows
    ur = copy(nom.u)
    @views ur[rows] .+= rule.α[rows] .+ pol.βB * (x .- nom.x)
    return Vector{Float64}(W.ocp.dynamics.f(x, ur))
end

# Period t's directions and its ratio test (the loop body of threaded_affine_directions).
function pw_directions(t::Int, x::Vector{Float64}, τ::Float64, split::Bool)
    W = _PW[]; s = W.solver; cl = W.ocp.control_limits
    t0 = time_ns(); g0 = _pw_gc()
    nom = s.nominal[t]; rule = s.update[t]
    δx = x - nom.x
    βδx, ωδx = SPARDDP.policy_actions!(rule, δx)
    du = rule.α .+ βδx
    dϕ = rule.ψ .+ ωδx
    dzl = rule.χl .- rule.Σ_L .* βδx
    dzu = rule.χu .+ rule.Σ_U .* βδx
    γ = 1.0; γd = 1.0
    @inbounds for i in eachindex(du)
        if cl.maskl[i]
            du[i] < 0 && (γ = min(γ, τ * (nom.u[i] - cl.l[i]) / -du[i]))
            if dzl[i] < 0
                g = τ * nom.zl[i] / -dzl[i]
                split ? (γd = min(γd, g)) : (γ = min(γ, g))
            end
        end
        if cl.masku[i]
            du[i] > 0 && (γ = min(γ, τ * (cl.u[i] - nom.u[i]) / du[i]))
            if dzu[i] < 0
                g = τ * nom.zu[i] / -dzu[i]
                split ? (γd = min(γd, g)) : (γ = min(γ, g))
            end
        end
    end
    W.dir[t] = (dx=δx, du=du, dϕ=dϕ, dzl=dzl, dzu=dzu)
    return (γ=γ, γd=γd, dz=SPARDDP._dz_max(cl, dzl, dzu), el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

# Period t's part of a trial point (the loop body of threaded_affine_rollout!).
function pw_rollout(t::Int, γ::Float64, γz::Float64, μ::Float64)
    W = _PW[]; s = W.solver; ocp = W.ocp; cl = ocp.control_limits
    t0 = time_ns(); g0 = _pw_gc()
    nom = s.nominal[t]; dir = W.dir[t]; cur = s.current[t]
    x, u, ϕ, zl, zu = cur.x, cur.u, cur.ϕ, cur.zl, cur.zu
    @. x = nom.x + γ * dir.dx
    @. u = nom.u + γ * dir.du
    @. ϕ = nom.ϕ + γ * dir.dϕ
    @. zl = nom.zl + γz * dir.dzl
    @. zu = nom.zu + γz * dir.dzu
    c =SPARDDP.stage_con(ocp, t).c(x, u)
    c1 = norm(c, 1); cϕ = dot(c, ϕ)
    ul = u - cl.l
    uu = cl.u - u
    bad = any((ul .<= 0) .* cl.maskl) || any((uu .<= 0) .* cl.masku) ||
          any((zl .<= 0) .* cl.maskl) || any((zu .<= 0) .* cl.masku)
    logl = 0.0; logu = 0.0; lv = 0.0
    if !bad
        logl = dot(log.(ul), cl.maskl)
        logu = dot(log.(uu), cl.masku)
        lv = t == ocp.N ? ocp.term_objective.l(x, u)[1] : SPARDDP.stage_obj(ocp, t).l(x, u)[1]
    end
    return (c1=c1, cϕ=cϕ, logl=logl, logu=logu, lv=lv, bad=bad, el=(time_ns() - t0) / 1e9, gc=_pw_gc() - g0)
end

function pw_nominal(t::Int, advance::Bool)
    s = _PW[].solver
    advance && ((s.nominal[t], s.current[t]) = (s.current[t], s.nominal[t]))
    return s.nominal[t]
end

pw_memory() = Sys.maxrss() / 2^20

# ------------------------------------------------------------- coordinator --

mutable struct ProcsMain
    pids::Vector{Int}
    owner::Vector{Int}           # the process of each period
    shared::Vector{Any}
    last_k::Int                  # iteration of the last backward pass
    # The state before the first period. solve! copies the coordinator's unused
    # `current` over its `nominal` after every accepted step, so the
    # coordinator's trajectory is not to be read between the start and the end.
    x1::Vector{Float64}
    exits::Int                   # solves finished so far
    bv_sweep::Union{Nothing, Int}    # feeder blocks recurred by the workers (their number; 0: not; asked once, after the first step 1)
    chunks::Vector{UnitRange{Int}}   # FILTERDDP_PROCS_CHUNKED: the periods of each chunk (chunk c on worker c); empty: rounds
    tries::Vector{Float64}       # FILTERDDP_PROCS_ONEBYONE=auto: this solve's first two times, merges and one by one
end
const _PM = Ref{Any}(nothing)

# f(t) on the process of every period t, all at once.
function _pm_all(f, M::ProcsMain, N::Int)
    out = Vector{Any}(undef, N)
    @sync for t in 1:N
        @async out[t] = f(t, M.owner[t])
    end
    return out
end

function procs_backward_pass!(solver::SPARDDP.Solver{T, nx, nu, nc}, ocp, traj, d, options) where {T, nx, nu, nc}
    M = _PM[]::ProcsMain
    N = ocp.N
    μ = Float64(d.μ)
    cl = ocp.control_limits
    t_start = time_ns()
    fresh = d.k == 0 && d.j == 0                   # a new solve: the workers take the starting point
    advance = !fresh && d.k != M.last_k            # the last trial point was accepted
    M.last_k = d.k
    fresh && (M.x1 = Vector{Float64}(traj[1].x))

    # every worker: the accepted point becomes the nominal one, and its collection of the pass
    r0 = Vector{Any}(undef, length(M.pids))
    @sync for (i, p) in enumerate(M.pids)
        @async r0[i] = remotecall_fetch(pw_pass_start, p, advance)
    end
    t_0 = time_ns()

    # 1. every period: its stage data and its function of the two end states
    r1 = _pm_all((t, w) -> remotecall_fetch(pw_step1, w, t, d.k, μ, fresh ? traj[t] : nothing), M, N)
    if any(isnothing, r1)
        d.status = 1
        @printf("FILTERDDP_PROCS_FAIL iteration=%d step=1 periods=%s\n", d.k, string(findall(isnothing, r1)))
        return true
    end
    t_1 = time_ns()

    frozen_payload=isempty(get(ENV,"FILTERDDP_FROZEN_CAPTURE_DIR","")) ? nothing : fc_before(M,nx,d.k,d.j,μ)

    value_ref=isempty(get(ENV,"FILTERDDP_VALUE_GROUPING","")) ? nothing : vg_reference_before(M.shared,nx,d.k,d.j,M.exits)

    # 2. the rounds
    isval = falses(N + 1); isval[N+1] = true
    rounds = 0; merges = 0; pair_sum = 0.0; pair_max = 0.0; pair_gc = 0.0; pair_gc_max = 0.0
    n = N + 1; h = 1
    fresh && empty!(M.tries)
    how = _procs_onebyone()
    onebyone = how == "auto" ? (length(M.tries) < 2 ? length(M.tries) == 1 : M.tries[2] < M.tries[1]) : how != "0"
    if M.bv_sweep === nothing
        M.bv_sweep = remotecall_fetch(pw_bv_sweep_here, M.pids[1])
    end
    M.bv_sweep > 0 && (onebyone = false)
    if M.bv_sweep > 0
        # feeder blocks (FILTERDDP_VALUE_BLOCKS): the ordinary recursion, the
        # feeders split over the workers, all reading the shared segments
        parts = min(length(M.pids), M.bv_sweep)
        res = Vector{Any}(undef, parts)
        @sync for p in 1:parts
            @async res[p] = remotecall_fetch(pw_bv_sweep, M.pids[p], N, p, parts)
        end
        merges = N * M.bv_sweep
        pair_sum = sum(r.el for r in res); pair_max = maximum(r.el for r in res)
        pair_gc = sum(r.gc for r in res); pair_gc_max = maximum(r.gc for r in res)
        h = n
    elseif onebyone
        r = remotecall_fetch(pw_onebyone, M.pids[1], N, _procs_onebyone_threads(length(M.pids), nx))
        merges = N; pair_sum = pair_max = r.el; pair_gc = pair_gc_max = r.gc
        h = n
    elseif !isempty(M.chunks)
        # chunked scan (FILTERDDP_PROCS_CHUNKED): reduce, rounds over the summaries, close
        P = length(M.chunks)
        tc0 = time_ns()
        r1c = Vector{Any}(undef, P)
        @sync for (c, r) in enumerate(M.chunks)
            @async r1c[c] = remotecall_fetch(pw_chunk_reduce, M.pids[c], c, first(r), last(r))
        end
        tc1 = time_ns()
        sval = falses(P + 1); sval[P+1] = true
        ns = P + 1; hs = 1; srounds = 0; smerges = 0; smax = 0.0; ssum = 0.0; sgc = 0.0
        while hs < ns
            prs = Tuple{Int, Int}[]
            for i in 1:2hs:ns
                mid = i + hs
                mid > ns && continue
                for c in i:mid-1; push!(prs, (c, mid)); end
            end
            res = Vector{Any}(undef, length(prs))
            nt = _procs_lend(length(M.pids), length(prs))
            @sync for (q, (c, mid)) in enumerate(prs)
                @async res[q] = remotecall_fetch(pw_sum_combine, M.pids[mod1(q, length(M.pids))], c, mid, sval[mid], mid == P + 1, nt)
            end
            for (c, mid) in prs; sval[c] = sval[mid]; end
            srounds += 1; smerges += length(prs)
            smax += maximum(r.el for r in res); ssum += sum(r.el for r in res); sgc += sum(r.gc for r in res)
            hs *= 2
        end
        tc2 = time_ns()
        r3c = Vector{Any}(undef, P)
        @sync for (c, r) in enumerate(M.chunks)
            @async r3c[c] = remotecall_fetch(pw_chunk_close, M.pids[c], c, first(r), last(r), P)
        end
        tc3 = time_ns()
        rounds = srounds + 2
        merges = sum(length(r) - 1 for r in M.chunks) + smerges + N
        pair_max = maximum(r.el for r in r1c) + smax + maximum(r.el for r in r3c)
        pair_sum = sum(r.el for r in r1c) + ssum + sum(r.el for r in r3c)
        pair_gc = sum(r.gc for r in r1c) + sgc + sum(r.gc for r in r3c)
        pair_gc_max = max(maximum(r.gc for r in r1c), maximum(r.gc for r in r3c))
        @printf("FILTERDDP_PROCS_CHUNKS iteration=%d chunks=%d reduce_s=%.6f reduce_max_s=%.6f top_s=%.6f top_rounds=%d top_max_sum_s=%.6f close_s=%.6f close_max_s=%.6f\n",
                d.k, P, (tc1 - tc0) / 1e9, maximum(r.el for r in r1c), (tc2 - tc1) / 1e9, srounds, smax,
                (tc3 - tc2) / 1e9, maximum(r.el for r in r3c))
        h = n
    end
    while h < n
        pairs = Tuple{Int, Int}[]
        for i in 1:2h:n
            mid = i + h
            mid > n && continue
            for t in i:mid-1; push!(pairs, (t, mid)); end
        end
        res = Vector{Any}(undef, length(pairs))
        nt = _procs_lend(length(M.pids), length(pairs))
        @sync for (q, (t, mid)) in enumerate(pairs)
            @async res[q] = remotecall_fetch(pw_combine,
                get(ENV, "FILTERDDP_PROCS_BALANCED", "0") == "1" ? M.pids[mod1(q, length(M.pids))] : M.owner[t],
                t, mid, isval[mid], mid == N + 1, nt)
        end
        for (t, mid) in pairs; isval[t] = isval[mid]; end
        rounds += 1; merges += length(pairs)
        pair_sum += sum(r.el for r in res); pair_max += maximum(r.el for r in res); pair_gc += sum(r.gc for r in res)
        pair_gc_max = max(pair_gc_max, maximum(r.gc for r in res))
        h *= 2
    end
    t_2 = time_ns()
    if how == "auto" && M.bv_sweep == 0 && length(M.tries) < 2
        push!(M.tries, (t_2 - t_1) / 1e9)
        length(M.tries) == 2 && @printf("FILTERDDP_PROCS_CHOICE merges_s=%.6f onebyone_s=%.6f taken=%s\n",
                                        M.tries[1], M.tries[2], M.tries[2] < M.tries[1] ? "onebyone" : "merges")
    end
    isempty(get(ENV,"FILTERDDP_VALUE_GROUPING","")) || vg_reference_after(M.shared,nx,value_ref,d.k,d.j)

    # the multiplier recursion of the dual residual (vectors only; f_x is the identity)
    λs = Vector{Vector{Float64}}(undef, N)
    λ = zeros(nx)
    for t in N:-1:1
        λs[t] = λ
        λ = r1[t].lx + λ
        λ = λ + r1[t].cxϕ
    end

    # 3. every period with the value function after it
    r3 = _pm_all((t, w) -> remotecall_fetch(pw_step3, w, t, μ, λs[t], t == N, onebyone), M, N)
    if any(isnothing, r3)
        d.status = 1
        @printf("FILTERDDP_PROCS_FAIL iteration=%d step=3 periods=%s\n", d.k, string(findall(isnothing, r3)))
        return true
    end
    t_3 = time_ns()

    # the pass's scalars, in the order of the sequential pass
    d.status = 0
    d.barrier_lagrangian_curr = 0.0
    d.primal_1_curr = 0.0
    d.primal_inf = 0.0
    d.cs_inf_μ = 0.0
    d.cs_inf_0 = 0.0
    d.objective = 0.0
    d.dual_inf = 0.0
    d.expected_change_L = 0.0
    ϕ_norm = 0.0
    z_norm = 0.0
    for t in N:-1:1
        s, p = r1[t], r3[t]
        d.objective += s.lval
        d.primal_1_curr += s.c1
        d.primal_inf = max(d.primal_inf, s.cinf)
        d.barrier_lagrangian_curr -= μ * s.logsum
        d.cs_inf_0 = max(d.cs_inf_0, s.cs0)
        d.cs_inf_μ = max(d.cs_inf_μ, s.csμ)
        d.barrier_lagrangian_curr += s.cϕ
        d.dual_inf = max(d.dual_inf, p.dual)
        z_norm += p.zl_sum
        z_norm += p.zu_sum
        ϕ_norm += p.ϕ1
        d.expected_change_L += p.e1
        d.expected_change_L += p.e2
    end
    ni = (cl.nl + cl.nu) * N
    scaling_dual = max(options.s_max, (ϕ_norm + z_norm) / max(ni + nc * N, 1.0)) / options.s_max
    scaling_cs = max(options.s_max, z_norm / max(ni, 1.0)) / options.s_max
    d.dual_inf /= scaling_dual
    SPARDDP._DUAL_SCALING[] = scaling_dual
    d.cs_inf_0 /= scaling_cs
    d.cs_inf_μ /= scaling_cs
    d.barrier_lagrangian_curr += d.objective
    d.reg_last = 0.0
    isempty(get(ENV,"FILTERDDP_FROZEN_CAPTURE_DIR","")) || fc_after(frozen_payload,M,d,options,ocp)

    if get(ENV, "FILTERDDP_SCREEN_ABLATION_ORIGINAL_BOUNDS", "0") == "1"
        @printf("FILTERDDP_ORIGINAL_PRIMAL iteration=%d barrier_iteration=%d original_max=%.12e primal_inf=%.12e objective=%.12e\n",
                d.k, d.j, maximum(r.original_max for r in r1), d.primal_inf, d.objective)
    end

    # Wall times of the three steps as the coordinator sees them, and beside
    # them what the periods' own clocks say: the slowest period (max) and all
    # of them (sum). The difference between a step's wall time and its slowest
    # period is the cost of running it as separate processes. The periods'
    # times include their collections: gc_sum_s is the collector's time over
    # all periods of the pass, gc_max_s the longest it held one period.
    # start_s: the start of the pass on every worker (with FILTERDDP_PROCS_GC=pass
    # its one collection), start_max_s the slowest worker's.
    @printf("FILTERDDP_PROCS_PASS iteration=%d barrier_iteration=%d stages=%d workers=%d rounds=%d combinations=%d start_s=%.6f step1_s=%.6f rounds_s=%.6f step3_s=%.6f total_s=%.6f start_max_s=%.6f pre_max_s=%.6f pre_sum_s=%.6f pair_max_s=%.6f pair_sum_s=%.6f post_max_s=%.6f post_sum_s=%.6f gc_sum_s=%.6f gc_max_s=%.6f objective=%.12e primal_inf=%.6e dual_inf=%.6e cs_inf=%.6e mu=%.6e barrier_err=%.6e\n",
            d.k, d.j, N, length(M.pids), rounds, merges, (t_0 - t_start) / 1e9, (t_1 - t_0) / 1e9, (t_2 - t_1) / 1e9, (t_3 - t_2) / 1e9,
            (time_ns() - t_start) / 1e9, maximum(r.el for r in r0), maximum(r.el for r in r1), sum(r.el for r in r1), pair_max, pair_sum,
            maximum(r.el for r in r3), sum(r.el for r in r3),
            sum(r.gc for r in r0) + sum(r.gc for r in r1) + pair_gc + sum(r.gc for r in r3),
            max(maximum(r.gc for r in r0), maximum(r.gc for r in r1), pair_gc_max, maximum(r.gc for r in r3)),
            d.objective, d.primal_inf, d.dual_inf, d.cs_inf_0, μ, max(d.dual_inf, d.cs_inf_μ, d.primal_inf))
    return true
end

function procs_affine_directions(solver, ocp, d, τ::T) where T
    M = _PM[]::ProcsMain
    N = ocp.N
    t0 = time_ns()
    xs = Vector{Vector{Float64}}(undef, N)
    xs[1] = M.x1                                          # the initial state: the same in every iterate
    for t in 1:N-1
        xs[t+1] = remotecall_fetch(pw_state_step, M.owner[t], t, xs[t])
    end
    t1 = time_ns()
    split = SPARDDP._split_step()
    r = _pm_all((t, w) -> remotecall_fetch(pw_directions, w, t, xs[t], Float64(τ), split), M, N)
    γmax = T(minimum(x.γ for x in r))
    γdual = split ? T(minimum(x.γd for x in r)) : T(NaN)
    @printf("FILTERDDP_PROCS_DIRECTIONS iteration=%d chain_s=%.6f directions_s=%.6f dir_max_s=%.6f dir_sum_s=%.6f gc_sum_s=%.6f gamma_max=%.6e gamma_dual=%.6e\n",
            d.k, (t1 - t0) / 1e9, (time_ns() - t1) / 1e9, maximum(x.el for x in r), sum(x.el for x in r),
            sum(x.gc for x in r), γmax, γdual)
    E = Vector{Vector{T}}()
    return SPARDDP.AffineDirections{T}(E, E, E, E, E, γmax, γdual, T(maximum(x.dz for x in r)))
end

function procs_affine_rollout!(solver, ocp, d, dir, γ::T) where T
    M = _PM[]::ProcsMain
    N = ocp.N
    μ = Float64(d.μ)
    γz = SPARDDP._multiplier_step(dir, γ)
    t0 = time_ns()
    r = _pm_all((t, w) -> remotecall_fetch(pw_rollout, w, t, Float64(γ), Float64(γz), μ), M, N)
    d.status = 0
    d.primal_1_next = T(0.0)
    d.barrier_lagrangian_next = T(0.0)
    bad = false
    for t in 1:N                                   # sums in the order of the sequential rollout
        d.primal_1_next += r[t].c1
        d.barrier_lagrangian_next += r[t].cϕ
        if r[t].bad
            d.status = 2
            bad = true
            break
        end
        d.barrier_lagrangian_next -= μ * r[t].logl
        d.barrier_lagrangian_next -= μ * r[t].logu
        d.barrier_lagrangian_next += r[t].lv
    end
    @printf("FILTERDDP_PROCS_TRIAL iteration=%d gamma=%.6e wall_s=%.6f trial_max_s=%.6f trial_sum_s=%.6f gc_sum_s=%.6f rejected=%d gamma_z=%.6e\n",
            d.k, γ, (time_ns() - t0) / 1e9, maximum(x.el for x in r), sum(x.el for x in r), sum(x.gc for x in r), bad, γz)
    return true
end

# When the solve stops: the trajectory back to the coordinator's solver.
function procs_solve_exit(solver)
    M = _PM[]::ProcsMain
    N = solver.ocp.N
    advance = solver.data.k != M.last_k            # the last accepted point was not followed by a pass
    els = _pm_all((t, w) -> remotecall_fetch(pw_nominal, w, t, advance), M, N)
    for t in 1:N; solver.nominal[t] = els[t]; end
    M.last_k = solver.data.k
    # After the warm-up solve every worker collects in full, as the driver does
    # for its own process, so that the timed solve starts with nothing but old
    # objects on each heap. Without it each worker's first collection of the
    # timed solve sweeps its whole heap (0.36 s on ieee123, 0.75 s on med2522),
    # and a pass waits for whichever worker is collecting: with 24 workers
    # nearly every pass of ieee123 T=24 carried one such pause.
    M.exits += 1
    if M.exits == 1 && get(ENV, "FILTERDDP_WARMUP", "0") != "0"
        @sync for p in M.pids
            @async remotecall_fetch(pw_full_gc, p)
        end
    end
    @printf("FILTERDDP_PROCS_MEMORY coordinator_maxrss_mib=%.1f worker_maxrss_mib_max=%.1f worker_maxrss_mib_sum=%.1f\n",
            Sys.maxrss() / 2^20, maximum(remotecall_fetch(pw_memory, p) for p in M.pids),
            sum(remotecall_fetch(pw_memory, p) for p in M.pids))
    return nothing
end

# Call after the workers exist and have this file and the driver loaded.
function procs_install(system::String, T::Int, nx::Int; data=nothing)
    pids = workers()
    (isempty(pids) || pids == [1]) && error("procs_pass.jl needs worker processes (addprocs)")
    owner = [pids[(t - 1) % length(pids) + 1] for t in 1:T]
    len = 3nx * nx + 2nx
    # feeder blocks: a period's segment holds only the blocks
    bv = !isnothing(data) && bv_install!(data, T, nothing; quiet=true)
    bv && (len = min(len, bv_block_length(data)))
    # chunked scan: consecutive periods per worker, chunk c on worker c, and a summary segment per chunk
    chunks = UnitRange{Int}[]
    if _procs_chunked() && _procs_onebyone() != "1" && !bv && T > length(pids)
        P = length(pids)
        # Only where it is shallower: the rounds' depth is the sum over rounds of
        # ceil(combinations / workers); the chunked scan's is (chunk - 1) full
        # combinations, the rounds over P + 1 summaries, and chunk closing ones
        # (a closing combination is counted as 0.4 of a full one).
        depth(n) = (d = 0; h = 1; while h < n; k = sum(min(h, n - i - h + 1) for i in 1:2h:n if i + h <= n); d += cld(k, P); h *= 2; end; d)
        m = cld(T, P)
        d_rounds = depth(T + 1); d_chunked = (m - 1) + depth(P + 1) + 0.4m
        @printf("PROCS_CHUNKED: depth in combinations, rounds %d, chunked %.1f (chunks of up to %d periods): %s\n",
                d_rounds, d_chunked, m, d_chunked < d_rounds ? "chunked" : "rounds kept")
        if d_chunked < d_rounds
            q, r = divrem(T, P); a = 1
            for c in 1:P
                b = a + q - 1 + (c <= r ? 1 : 0)
                push!(chunks, a:b); owner[a:b] .= pids[c]; a = b + 1
            end
        end
    end
    sums = Any[SharedArray{Float64}((len,); pids=vcat(myid(), pids)) for _ in chunks]
    shared = Any[SharedArray{Float64}((len,); pids=vcat(myid(), pids)) for _ in 1:T]
    t0 = time()
    info = Vector{Any}(undef, length(pids))
    @sync for (i, p) in enumerate(pids)
        @async info[i] = remotecall_fetch(procs_worker_setup, p, system, T, findall(==(p), owner), shared, sums)
    end
    _PM[] = ProcsMain(pids, owner, shared, -1, Float64[], 0, nothing, chunks, Float64[])
    _procs_onebyone() == "0" || println("PROCS_ONEBYONE: ", _procs_onebyone(), bv ? ", not used (feeder blocks)" : ", periods closed in sequence with $(_procs_onebyone_threads(length(pids), nx)) BLAS threads")
    isempty(chunks) || println("PROCS_CHUNKED: ", length(chunks), " chunks of ", minimum(length, chunks), "-", maximum(length, chunks), " periods")
    SPARDDP.BACKWARD_PASS_HOOK[] = procs_backward_pass!
    SPARDDP.AFFINE_DIRECTIONS_HOOK[] = procs_affine_directions
    SPARDDP.AFFINE_ROLLOUT_HOOK[] = procs_affine_rollout!
    SPARDDP.SOLVE_EXIT_HOOK[] = procs_solve_exit
    @printf("PROCS_SWEEP installed: %d workers for %d periods (at most %d periods a worker), collector=%s, right-sided merge=%s, threads lent up to %s, setup %.1f s (slowest worker %.1f s), worker memory %.0f MiB at most, shared %.1f MiB\n",
            length(pids), T, maximum(count(==(p), owner) for p in pids), get(ENV, "FILTERDDP_PROCS_GC", "auto"),
            get(ENV, "FILTERDDP_PAIRED_RIGHT", "0"), get(ENV, "FILTERDDP_PROCS_LEND", "1"), time() - t0,
            maximum(x.setup_s for x in info), maximum(x.rss_mib for x in info), T * len * 8 / 2^20)
    return nothing
end

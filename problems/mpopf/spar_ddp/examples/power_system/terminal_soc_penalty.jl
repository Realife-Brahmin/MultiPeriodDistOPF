# Soft terminal state-of-charge penalty -- the single source of truth.
#
# Standing instruction (user, 2026-09-18): terminal SOC is ALWAYS a soft
# constraint, in every algorithm. The objective carries
#
#     + gamma * sum_j (B_j^T - B_j^0)^2        (B in p.u.h)
#
# with gamma FIXED PER SYSTEM and independent of the horizon T. Every solver
# (FilterDDP driver, centralized Ipopt, and tADMM / run_bf when they are next
# run) must read gamma from here, so no two codes can ever solve different
# problems. gamma is NOT C_B: C_B prices battery power in every period
# (C_B * P_B^2); gamma prices only where the energy ends up.
#
# Sizing rule: the marginal penalty 2*gamma*dB equals the mean market value of
# energy, cbar * kVA_B, at a deviation dB of 10% of the system's median battery
# energy rating B_R. So gamma = 5 * cbar * kVA_B / median(B_R):
#   - soft: small deviations cost less than the energy is worth, so the battery
#     may still end off B^0 when arbitrage pays for it;
#   - binding: a full 30%-SOC discharge from B^0 = 62.5% costs ~3.25x the energy
#     value at the margin, so it will not dump its store for free at T;
#   - not overpowering: even that worst case is a few percent of the objective;
#   - convex for any gamma > 0.
# Inputs measured 2026-09-18 from the periodic exports: cbar = 0.14 $/kWh at
# every T (periodic sampling makes the mean exact), kVA_B = 1000, and median
# B_R = 0.039998 / 0.021282 / 1.666800 p.u.h. Ratings do not change with T,
# hence neither does gamma.
const GAMMA_TERMINAL_BY_SYSTEM = Dict(
    "ieee123C_1ph"  => 1.75e4,
    "ieee2522C_1ph" => 3.29e4,
    "large10kC_1ph" => 4.20e2,
    # Same rule, 2026-11-17, from the single-substation decks' batteries (median B_R
    # 0.023151 and, at sf6937's load scale 0.6, 0.6 * 0.054819 p.u.h): med3980 and sf6937.
    "ieee9500xf_sub1_1ph"     => 3.02e4,
    "smartds_p1u_xf_sub1_1ph" => 2.13e4,
    # Common-source decks, 2026-12-28 (med3980's fleet unchanged; sf6937 at full load, 0.054819 p.u.h)
    "ieee9500xf_common_1ph"     => 3.02e4,
    "smartds_p1u_xf_common_1ph" => 1.28e4,
    # SMART-DS P34U, 2026-12-28 (median B_R 0.024598 p.u.h)
    "smartds_p34u_xf_common_1ph" => 2.85e4,
    # P34U with batteries and PV on 5% and 2.5% of the buses, 2026-12-29: the full deck's value, so that only the
    # number of units changes (median ratings 6.12 and 5.93 kW against 6.15)
    "smartds_p34u_xf_common_der5_1ph"   => 2.85e4,
    "smartds_p34u_xf_common_der2p5_1ph" => 2.85e4,
)

# Battery power penalty C_B -- per-system, one number each (user, 2026-09-26).
# The objective carries C_B * kVA_B^2 * dt * sum_{j,t} P_B^2. Away from its
# bounds a battery then follows P_B(t) = (c_t - lambda) / (2 C_B) kW, so its
# peak swing is (c_max - cbar) / (2 C_B) whatever its size. The rule asks that
# swing to be alpha times the system's MEDIAN battery rating:
#     C_B = (c_max - cbar) / (2 * alpha * median P_rated),  alpha = 3,
# with c_max - cbar = 0.06 $/kWh (the periodic price at full resolution; the
# same on all three feeders). Median ratings 10.0 / 5.32 / 416.7 kW. At alpha = 3
# large10k's batteries move 99.6% of the energy they move with no penalty and
# fill their energy window (Ipopt, T = 24; IPOPT_WITHOUT_CB.md), against 5% use
# at the earlier uniform C_B = 1e-3. Like gamma, C_B never varies with T.
# Selected by REDUCED_CB=system in both the FilterDDP and the Ipopt driver.
const CB_BY_SYSTEM = Dict(
    "ieee123C_1ph"  => 1.0e-3,
    "ieee2522C_1ph" => 1.9e-3,
    "large10kC_1ph" => 2.4e-5,
    # Same rule, 2026-11-17 (median P_rated 5.788 and 0.6 * 13.705 kW): med3980 and sf6937.
    "ieee9500xf_sub1_1ph"     => 1.7e-3,
    "smartds_p1u_xf_sub1_1ph" => 1.2e-3,
    "ieee9500xf_common_1ph"     => 1.7e-3,
    "smartds_p1u_xf_common_1ph" => 7.3e-4,    # median P_rated 13.705 kW
    "smartds_p34u_xf_common_1ph" => 1.6e-3,   # median P_rated 6.149 kW
    "smartds_p34u_xf_common_der5_1ph"   => 1.6e-3,
    "smartds_p34u_xf_common_der2p5_1ph" => 1.6e-3,
)

"""C_B from a REDUCED_CB setting: a number, or "system" for CB_BY_SYSTEM."""
function battery_cb(system::AbstractString, spec::AbstractString)
    spec == "system" || return parse(Float64, spec)
    haskey(CB_BY_SYSTEM, system) ||
        error("no C_B fixed for system $system; add it to terminal_soc_penalty.jl")
    return CB_BY_SYSTEM[system]
end

# Near-optimality primal infeasibility threshold -- per-system.
# These are the paper's reporting thresholds (Table V in lean_results.tex).
# The race script (run_matched_ipopt_race.sh) reads the same values.
const NEAR_OPT_PRIMAL_BY_SYSTEM = Dict(
    "ieee123C_1ph"  => 1e-6,
    "ieee2522C_1ph" => 1e-5,
    "large10kC_1ph" => 1e-5,       # 1e-4 until 2026-10-11 (user: "1e-5 is the sweet spot")
    "ieee9500xf_sub1_1ph"     => 1e-5,    # med3980, 2026-11-17: as the other two large systems
    "smartds_p1u_xf_sub1_1ph" => 1e-5,    # sf6937
    "ieee9500xf_common_1ph"     => 1e-5,
    "smartds_p1u_xf_common_1ph" => 1e-5,
    "smartds_p34u_xf_common_1ph" => 1e-5,
    "smartds_p34u_xf_common_der5_1ph"   => 1e-5,
    "smartds_p34u_xf_common_der2p5_1ph" => 1e-5,
)

"""True when the soft terminal SOC penalty is on (TERMINAL_SOC_SOFT=1).
Opt-in only so that runs already in flight, which read the same driver file,
keep their original formulation bit for bit."""
terminal_soc_soft() = get(ENV, "TERMINAL_SOC_SOFT", "0") == "1"

function gamma_terminal(system::AbstractString)
    haskey(ENV, "GAMMA_TERMINAL_OVERRIDE") && return parse(Float64, ENV["GAMMA_TERMINAL_OVERRIDE"])
    haskey(GAMMA_TERMINAL_BY_SYSTEM, system) ||
        error("no terminal-SOC gamma fixed for system $system; add it to terminal_soc_penalty.jl")
    return GAMMA_TERMINAL_BY_SYSTEM[system]
end

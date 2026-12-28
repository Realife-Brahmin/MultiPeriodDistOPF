# Chronological OpenDSS replay of a dispatch: the battery energies are set once,
# before period 1, and from then on only OpenDSS's own Storage elements carry
# them from period t to t+1. opendss_check.jl, the older check, disables Storage
# and solves every period as a separate power flow; it says nothing about energy.
#
# The replay itself is the one written for the tADMM review
# (problems/mpopf/tadmm/review_pilot/sequential_dss.jl). This file gives it a
# SPAR-DDP or a centralized Ipopt solution, neither of which stores the
# end-of-period energies under the name it reads (:B), and prints one line.
#
#   REDUCED_PROFILE=periodic julia --startup-file=no --project=problems/mpopf/spar_ddp \
#     problems/mpopf/spar_ddp/examples/power_system/opendss_chronological.jl \
#     <system> <T> <solution.jls> [label] [model|dss]
#
# model: the battery efficiency the solution was computed with (the verdict).
# dss:   the efficiencies in the system's own files (95% each way), to see what
#        a lossless solution leaves out.
# OPENDSS_CHRONO_TABLES=<dir>: keep the per-battery, per-bus, per-line tables.
#
# execution=pass: every power flow converged, no voltage limit violated, every
# battery delivered the commanded power, and no energy left its limits, all to
# 1e-5 pu. The state differences from the optimizer are printed beside it.
using Printf, Serialization
const REPO_ROOT = get(ENV, "CHRONO_REPO_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..", "..", "..")))
include(joinpath(REPO_ROOT, "problems", "mpopf", "tadmm", "review_pilot", "sequential_dss.jl"))

function chronological(system, T, solfile, label, efficiency)
    ptag = haskey(ENV, "REDUCED_PROFILE") ? "_" * ENV["REDUCED_PROFILE"] : ""
    instance = joinpath(REPO_ROOT, "problems", "mpopf", "spar_ddp", "results", "network_filterddp",
                        "network_data_$(system)_T$(T)$(ptag).jls")
    data = deserialize(instance)
    sol = Dict{Symbol,Any}(deserialize(solfile))
    data[:T] == T == length(sol[:u]) || error("solution does not match $system T=$T")
    get!(sol, :system, system) == system || error("solution is for $(sol[:system]), not $system")
    # The replay reads the net battery powers from the lossless layout, which a lossy
    # solution's controls start with (control_layout.jl); the energies need the drain.
    eta = get(sol, :eta_charge, get(sol, :eta, 1.0))
    _, nu = SequentialDSS.control_layout(data; eta=1.0)
    ix = SequentialDSS.control_layout(data; eta=length(sol[:u][1]) > nu ? eta : 1.0)[1]
    dt = data[:delta_t_h]
    # End-of-period energies as the optimizer has them: DDP stores the energy at
    # the start of each period (:x). Without either, they are summed from the
    # powers and the comparison with the optimizer's energies is not independent.
    source = haskey(sol, :B) ? "B" : haskey(sol, :x) ? "x" : "summed"
    if source != "B"
        B = zeros(length(data[:Bset]), T)
        e = Float64[data[:B0_pu][j] for j in data[:Bset]]
        for t in 1:T
            e = (source == "x" ? sol[:x][t] : e) .- dt .* sol[:u][t][ix.drain]
            B[:, t] = source == "x" && t < T ? sol[:x][t+1] : e
        end
        sol[:B] = B
    end
    sol[:u] = [u[1:nu] for u in sol[:u]]
    t0 = time()
    mktempdir() do tmp
        keep = get(ENV, "OPENDSS_CHRONO_TABLES", "")
        out = isempty(keep) ? joinpath(tmp, "tables") : joinpath(keep, "$(label)_$(efficiency)")
        file = joinpath(tmp, "solution.jls")
        serialize(file, sol)
        r = withenv("BATTERY_EFFICIENCY" => nothing) do
            redirect_stdout(devnull) do
                SequentialDSS.replay(instance, file, out; efficiency=efficiency, repo=REPO_ROOT)
            end
        end
        verdict = r["dispatch_energy_execution_pass"] ? "pass" : "FAIL"
        @printf("OPENDSS_CHRONOLOGICAL %s | %s T=%d batteries=%d efficiency=%.2f | execution=%s converged=%s | battery power not delivered: %.2e kW at most, %d battery-periods | energy: OpenDSS against optimizer (%s) %.2e kWh, cut short in %d battery-periods, outside limits %.2e kWh | voltage: largest difference %.2e pu, bus-periods outside limits %d | import: largest difference %.2e kW | cost %.6f replayed, %.6f commanded (%+.4f%%) | %.0f s\n",
                label, system, T, r["batteries"], r["used_charge_efficiency_min"], verdict, r["converged"],
                r["max_power_tracking_kw"], r["power_tracking_records"], source, r["max_engine_vs_opf_energy_kwh"],
                r["reserve_or_capacity_clamp_records"], r["max_engine_SOC_bound_kwh"], r["max_voltage_difference_pu"],
                r["voltage_violations"], r["max_substation_difference_kw"], r["replayed_objective"], r["command_objective"],
                100 * (r["replayed_objective"] / r["command_objective"] - 1), time() - t0)
    end
end

chronological(ARGS[1], parse(Int, ARGS[2]), ARGS[3],
              length(ARGS) >= 4 ? ARGS[4] : basename(ARGS[3]), length(ARGS) >= 5 ? ARGS[5] : "model")

# DDP scaling effort, November 16-17, 2026

Question (user): DDP's advantage over Ipopt should grow with the horizon, but on
large10k the ratio falls after `T=96` (October campaign, Ipopt / DDP at the 0.1%
rule: 2.47 at `T=96`, 1.67 at `T=144`, 1.29 at `T=288`). Find out why and fix it
with methods that help every system, and add the PESGM systems med3980 and
sf6937 as test cases. Branch `ddp-scaling-effort-nov16`. Exploratory: no
campaign row, solver default or paper is changed.

## Findings

1. **Why the ratio falls: the battery sweep runs out of workers.** The pairwise
   rounds do about (T/2) log2(T) full combinations a pass. On 63 workers they are
   7 combinations deep at `T=96` but 15 at `T=144` and 25 at `T=288`, each a dense
   n_B x n_B combination (n_B = 1020 on large10k).
2. **Chunked scan (`FILTERDDP_PROCS_CHUNKED=1`, commit 2c0fa98c), general.**
   Each worker reduces its run of consecutive periods, the rounds run over the 63
   summaries, each worker closes its periods: about 2T/P + log2(P) deep. Used only
   where a depth model says it is shallower (not at `T <= 96` on 63 workers).
   Same iterations and objective to every printed digit wherever compared.
   - Kamiak, large10k `T=144`, 63 workers, both arms in job 31842826 on one node
     (cn150): solve 132.4 s (rounds) -> **76.1 s** (chunked), 18 iterations each,
     objective 2707473.330909072887 each, OpenDSS clean (0 of 1,486,080
     bus-periods). The battery sweep 3.88 -> 1.88 s a pass (depth model 15 -> 9.2).
     For scale only (other node, other code): the October campaign's Ipopt took
     127 s (MA97) and 145 s (MA57) to full convergence at `T=144`.
   - Same job, large10k `T=288`: 237.0 s (rounds) -> **116.4 s** (chunked), 18
     iterations each, objective 2710205.787244017702 each, OpenDSS clean (0 of
     2,972,160 bus-periods). The battery sweep 7.27 -> 2.78 s a pass (depth model
     25 -> 12). The October campaign's Ipopt: 243 s (MA97), 381 s (MA57).
   - 309 PC, med2522 `T=24` on 4 workers (one feeder): battery sweep 103 -> 58 ms
     a pass, solve 32.7 -> 29.4 s, 52 iterations, same objective.
3. **Step 1 allocations (commit 83601e98), general, bit-identical.** Dense zero
   second derivatives, copies of sparse matrices, a rebuilt fixed-pattern
   Hessian: 0.54 -> 0.40 GiB a pass on large10k `T=6`, no full collection.
4. **Feeder blocks (`FILTERDDP_VALUE_BLOCKS`, commit dd58034b): large10k only.**
   The battery value function splits exactly by feeder where the feeders hang
   off the slack bus. large10k has 102 such feeders (193 -> 55 s sequential at
   `T=24`); ieee123, med2522 have one, and med3980 and sf6937 feed every
   substation through one line (`feeder_blocks.jl`, `feeder_blocks_dss.jl`). The
   user rejected topology-specific speedups (2026-10-06, again 2026-11-17): kept
   off by default as an observation and a lead for spatial decomposition.
5. **med3980 and sf6937 with one substation (commits bb23b311, 8cd23733,
   9f87b11e).** The shared parser reads named buses; fixed capacitors are modeled
   exactly (q = qC v, linear in the branch-flow voltage variable); decks
   `test_networks/ieee9500xf_sub1_1ph` and `smartds_p1u_xf_sub1_1ph`:
   substation 1 feeds the network radially through one tie per other area
   (`single_source_scan.jl`). Without capacitors neither solves at full load;
   with them med3980 does (load scale 1), sf6937 needs 0.6 (loads, capacitors,
   PV and batteries scaled together, `scale_deck.py`, `lambda_search.sh`).
   First runs (`new_systems_pipeline.sh`, 309 PC): Ipopt `T=24` solves both (103
   and 80 iterations), DDP `T=6` converges on both (99 and 88 iterations, within
   1.1e-5 and 1.3e-6 of Ipopt), every dispatch clean in OpenDSS (6e-6 pu or
   better). DDP needs many more iterations here than on large10k (13-18).

## med3980 against Ipopt (Kamiak job 31842910, one 64-core node)

Campaign protocol (`kamiak/new_systems_job.sh`): DDP on 63 worker processes,
Ipopt MA57/MA97 on one thread, shared load-flow start, full warm-up, every
dispatch clean in OpenDSS. Time to the 0.1% gap with primal infeasibility at
most 1e-5 (internal residuals for both, `near_opt_posthoc.py`,
`ipopt_trace_posthoc.py`), full solve in brackets:

| T | DDP | Ipopt MA57 | Ipopt MA97 | best Ipopt / DDP |
|---|---|---|---|---|
| 24 | 10.9 s (11.3) | 41.6 s (42.8) | 37.9 s (39.1) | 3.5 |
| 96 | 33.1 s (34.5) | 187.1 s (196.2) | 165.9 s (175.1) | 5.0 |
| 144 | 41.4 s (41.7) | | 235.3 s (248.5) | 5.7 |
| 288 | 81.8 s (82.3) | | 487.0 s (530.5) | 6.0 |

105 and 132 DDP iterations against 110 and 112 for Ipopt; DDP's final objective
within 1.8e-5 and 4.0e-5 of Ipopt's. On this single-feeder system the ratio
grows with the horizon. Logs in `kamiak/results_31842910_med3980/`.

## sf6937 against Ipopt (Kamiak job 31842911, same protocol)

Load scale 0.6 (one substation). Time to the 0.1% rule, full solve in brackets:

| T | DDP | Ipopt MA57 | Ipopt MA97 | best Ipopt / DDP |
|---|---|---|---|---|
| 24 | 33.5 s (36.9) | 66.2 s (68.3) | 62.4 s (64.8) | 1.9 |
| 96 | 134.3 s (141.7) | 365.4 s (377.6) | 333.2 s (346.2) | 2.5 |
| 144 | 165.9 s (176.8) | | 530.0 s (563.8) | 3.2 |
| 288 | 323.3 s (323.3) | | 1314.4 s (1439.1) | 4.1 |

118 and 184 DDP iterations against 102 and 127 for Ipopt; DDP's final objective
within 4.6e-6 and 1.6e-5 of Ipopt's; every dispatch clean in OpenDSS. At `T=96`
a pass takes 637 ms: battery sweep 341 ms (rounds, 7 deep on 63 workers; 506
batteries), step 1 212 ms, step 3 63 ms. The sweep and the iteration count are
the levers left here. Logs in `kamiak/results_31842911_sf6937/`.

## Separate primal and dual step lengths (`FILTERDDP_SPLIT_STEP=1`)

Most of sf6937's DDP steps were cut short by the fraction-to-the-boundary rule
(106 of 193 steps below 0.1 at `T=96`, no backtracks). The solver's existing
option gives the bound multipliers their own step, as Ipopt does. Iterations at
`T=24` (309 PC, `run_paired.sh count`, same objective to 5e-7 in every pair):

| | ieee123 | med2522 | med3980 | sf6937 | large10k |
|---|---|---|---|---|---|
| one step | 22 | 52 | 105 | 118 | 14 |
| separate steps | 25 | 48 | 86 | 83 | 14 |

At `T=48`: 24 -> 25, 60 -> 52, 115 -> 94, 153 -> 100, 14 -> 14 (sf6937's gain
grows with the horizon). Objectives agree to 2e-6, med3980 `T=48` to 1.3e-4.
Not yet in our solver: Ipopt's safeguard that pulls a bound multiplier back
towards mu / slack when it drifts too far (Waechter and Biegler 2006, the
source of the separate multiplier step).

(October's test, 60 against 31 on ieee123, was under the diagonal Hessian.)
Used for the two-repeat runs (`kamiak/campaign_job.sh`, `DDP_SPLIT=1`).
Stopping early and repairing (tADMM's step) was considered and not pursued:
DDP's objective enters the 0.1% band only a few iterations before its residual
reaches 1e-5 (sf6937 `T=96`: 159 against 175 of 184; med3980: 122 against 127).

## Why separate steps hurt large10k at `T=288` (December 28)

In the November campaign large10k `T=288` went from 18 to 61 iterations. Pulling the
multipliers back with the controls' backtracking (`FILTERDDP_SPLIT_STEP=2`, jobs
31873997-8) did not cure it: 59 iterations, about 304 s. Matched runs, one repeat each,
same code (4747e77a), data, start and worker setup (jobs 32329980-2, full warm-up):

| multipliers' step | iterations | solve |
|---|---|---|
| 0: same as the controls | 18 | 129.5 s |
| 1: their own | 61 | 314.6 s |
| 3: their own, never longer than the controls' | 22 | 138.6 s |

The paths part at the first step. The controls move 0.911 in all three; under option 1
the multipliers move 0.990, and the dual residual becomes 39 instead of 1.5. A
difference of 0.990 to 1 at the next step has the same effect (55 instead of 0.015; option 3
also has it there). The barrier problem counts as solved when its error is below
10 mu. The common step gets there at iteration 2 and lowers mu; option 1 stays at
mu = 1, backtracks, and spends some 40 iterations returning. Final objectives:
2710205.79 (option 0), 2710180.12 (1 and 3).

Option 3 at `T=24` (309 PC): 22, 51, 94, 96 iterations on ieee123, med2522, med3980,
sf6937, against 22, 52, 105, 118 with the common step and 25, 48, 86, 83 with option 1.

Logs: `kamiak/steps_dec28/` (`compare_paths.py` prints the paths), `local_309/option3_T24/`.

## OpenDSS with its own battery energies (December 28)

`opendss_check.jl` solves each period as a separate power flow, with the storage
elements off: it checks voltages, losses and import, not energy.
`opendss_chronological.jl` sets the energies once and lets OpenDSS's batteries carry
them; it is now part of the check after every run. Replay of all 22 saved November
DDP dispatches (`kamiak/chrono_dec28/`, job 32330016):

- lossless batteries, as they were optimized: all 22 pass (energies agree to 4e-7 kWh);
- the decks' 95% each way: all 22 fail. Batteries reach their 30% reserve and stop
  discharging; the cost is up to 0.6% higher, and med3980 and sf6937 have a few
  bus-periods outside the voltage limits at the longer horizons.

## Lossy batteries (December 28)

`BATTERY_EFFICIENCY=0.95`, in the DDP driver and in the matched Ipopt model:

    P_B = P_d - P_c,   w = P_d / eta - eta P_c,   B^t = B^(t-1) - dt w,   0 <= P_c, P_d <= P_B_R

`w`, the power drawn from the storage, takes the place `P_B` had in the battery block,
so the dynamics stay affine with the same matrices and the scan is unchanged. `P_B`,
`P_c`, `P_d` and the two equations are eliminated with the battery's bus. Charging and
discharging at once is allowed by the model and checked in every solution. With
efficiency 1 (the default) nothing changes: ieee123 `T=24` repeats its 23 iteration lines.

All timings above and in the November campaign are lossless.

## Files

- `kamiak/job.sh`: large10k rounds vs chunked (jobs 31842814, failed at launch on
  CRLF line endings; 31842826). `kamiak/results_31842826/`: summary, hardware and
  logs (gzipped). `kamiak/new_systems_job.sh`: med3980 and sf6937 against Ipopt.
- `local_309/`: logs of the 309 PC runs above (gzipped).
- `lambda_search_logs.tgz`, `first_runs_logs.tgz`: the load-scale search and the
  first runs on the new systems.
- `check_jacobian.jl`: stage Jacobian against central differences.

`T=144` and `T=288` (jobs 31843080, 31843081; MA97 only, the faster Ipopt at
`T<=96`) use the chunked scan (depth 15 -> 9.2 and 25 -> 12). DDP iterations:
med3980 129 and 155, sf6937 195 and 222 (Ipopt 112, 114, 134, 162). med3980
`T=144` ends 4.5e-4 above Ipopt's objective, inside the 0.1% rule but larger
than elsewhere (1e-5 to 1e-4). Logs in `kamiak/results_31843080_med3980/` and
`kamiak/results_31843081_sf6937/`.

## Not done

The step rule on the lossy problem at `T=288` (`~/kamiak_jobs/lossy_dec28`), then the lossy
campaign (two repeats, DDP and Ipopt), then the paper's numbers.

## Common-source decks for med3980 and sf6937 (2026-12-28)

`test_networks/ieee9500xf_common_1ph` and `smartds_p1u_xf_common_1ph` replace the
`_sub1_` decks from here on. There, one substation carried every area through closed
ties, and the idle power flow (batteries idle, PV at unity power factor) fell far
below the 0.95 limit; now every substation transformer starts from one supply bus and
all ties stay open, as the originals operate. Same buses, batteries and PV units;
sf6937 carries its full load (0.6 before), med3980's fixed capacitors are halved.

| idle voltage over the day, `T=24` | old deck | new deck |
|---|---|---|
| med3980 | 0.844-1.050 | 0.973-1.050 |
| sf6937 | 0.686-1.050 | 0.996-1.050 |

`T=24`, 95% batteries, iterations (objective), tolerance 1e-5 for DDP and 1e-6 for Ipopt:

| | DDP, common step | DDP, option 3 | Ipopt MA57 |
|---|---|---|---|
| med3980 | 65 (11879.994) | 58 (11879.994) | 55 (11879.786) |
| sf6937 | 47 (65327.391) | 41 (65325.772) | 45 (65325.577) |

On the old decks DDP took 108 and 128 and Ipopt 108 and 102. All six dispatches pass the
OpenDSS check with its own battery energies. Voltages: `idle_day_voltages.jl` (our
sweep, every hour) and `idle_voltages_opendss.jl`; logs in `local_309/common_source_T24/`.
med2522's idle voltage also falls to 0.881; its deck is unchanged.

## Start and step rule for the lossy campaign (2026-12-28)

Start (`price_start.jl` level 3, `BATTERY_START=0.45`): the import price at every bus,
the worth of losses on the cones, batteries near the middle of their power range with
their bound multipliers at mu / slack. `T=24` iterations, common step, tolerance 1e-5:

| | before | level 1 | level 2 | level 3 |
|---|---|---|---|---|
| ieee123 | 25 | 25 | 25 | 20 |
| med2522 | 55 | 55 | 55 | 52 |
| med3980 | 65 | 57 | 54 | 54 |
| sf6937 | 47 | 45 | 45 | 43 |

Ipopt with the same battery start: 19, 49, 55, 42 (21, 48, 55, 45 before); with
`bound_mult_init_method=mu-based` 19, 55, 52, 41, so it keeps its default.

Step rule, `T=288`, both on one node, tolerance 1e-6, one repeat, seconds (iterations):

| | common step (0) | capped step (3) |
|---|---|---|
| med2522 | 32.3 (77) | 32.2 (75) |
| med3980 | 40.5 (75) | 31.3 (56) |
| sf6937 | 87.9 (62) | 65.9 (46) |
| large10k | 107.1 (18) | 113.5 (21) |

Rule 3 it is. On sf6937 it stops one barrier value earlier (its scaled complementarity
falls just under 1e-6), with an objective 3e-5 higher; to 0.1% the times are 80.0 and
62.6 s. These jobs lacked `sequential_dss.jl`, so the replay with OpenDSS's own energies
did not run in them (the snapshot check passed); `campaign_job.sh` now refuses to start
without it. Logs in `kamiak/rule_start3_dec28/`, `local_309/price_start_T24/`.

## A larger system: SMART-DS P34U (2026-12-28)

`test_networks/smartds_p34u_xf_common_1ph`: NREL SMART-DS v1.0, San Francisco sub-region
P34U (the source files are fetched by `tools/fetch_test_systems.sh`, not kept here), turned
into the single-phase format by `problems/msopf/root_level/convert_to_1ph.jl
smartds_p34u_xf` and fed from one supply point like the med3980 and sf6937 decks. 14,953
buses (large10k has 10,320), 5,899 loads, 33.3 MW per phase at the dataset's own peak hour,
1,496 batteries and 1,496 PV units, 499 buses with both: 10% of all buses each, as large10k
has (user, 2026-12-28; the first version used 10% of the primary buses, 906 each). Each
fleet is 40% of the load. Radial, every tie open. gamma 2.85e4, C_B 1.6e-3 by the usual rules.

Power flow with batteries idle: with all 52 capacitor banks always in service, as the
converter writes them, the voltage reaches 1.084 pu on the three small substations. The
original opens a bank above 125 V (1.0417 pu); `capacitors_in_service.jl` applies that rule
over the idle day and leaves 35 banks (61% of the kvar). Then 0.998 to 1.050 pu over the
day, and 0.994 to 1.050 pu in OpenDSS at full load without PV: no bus outside the limits.

med2522 for comparison: its idle power flow converges but some bus is below 0.95 pu in all
24 hours (lowest 0.881, up to 1,777 of 2,522 buses). Its optimal dispatches are inside the
limits because the PV inverters supply reactive power.

First OPFs, on the version with 906 of each, `T=24`, 95% batteries, campaign start and tolerance 1e-6 (`local_309/p34u_T24/`):
Ipopt MA57 56 iterations, objective 86690.2926; DDP with the capped step 47 iterations,
86690.4132 (+0.00014%). Both pass the snapshot check and the replay with OpenDSS's own
battery energies, voltages 1.006 to 1.050 pu. DDP's time there (278 s, four workers, no
warm-up) is not a timing result.

## Matrix library: OpenBLAS or Intel MKL (2026-12-28)

Ipopt's result depends on its linear solver (MA57 or MA97). DDP has a choice of its own: the
library that does the dense matrix work of the battery merges. Julia's default is OpenBLAS; arms
ending in `-mkl` use Intel MKL 2025.0, for DDP through `FILTERDDP_BLAS_LIB` and for MA57 and MA97
by preloading it. The dynamic linker's bindings confirm that both HSL libraries then take their
dense kernels from MKL, and each DDP log names its library (`PROCS_BLAS`).

One merge on one core (Gold 6438Y+, `kamiak/matrix_library_dec28/merge_32331069.txt`), OpenBLAS to
MKL: 270 batteries 4.6 to 2.3 ms, 506 batteries 22.5 to 13.0 ms, 1,020 batteries 141 to 96 ms, 1,496
batteries 396 to 298 ms.

Full solves of large10k at `T=288` on one node (job 32331078, one repeat, all pass OpenDSS):

| | OpenBLAS | MKL | iterations |
|---|---|---|---|
| DDP | 113.5 s | 95.1 s | 21 |
| MA97 | 257.6 s | 270.2 s | 18 |
| MA57 | not run in this job (409.5 and 407.5 s in job 32330681) | 389.8 s | 18 |

DDP is 16% faster with MKL: 11.3 s less in the merges, 6.5 s less in the finish. Iterations are the
same and the objective agrees to 15 digits. MA97 does not gain: its three OpenBLAS runs span 257.6
to 268.9 s. MA57 is about 5% faster, across different nodes. On ieee123 at `T=24` neither method
gains (0.27 to 0.36 s for all six arms).

At `T=288` over the campaign (medians of two repeats or more, OpenBLAS to MKL): DDP med3980 31.8 to
29.5 s, sf6937 68.1 to 65.6 s, large10k 113.5 to 94.4 s; MA97 301.8 to 297.6, 448.4 to 455.4 and 266.7
to 263.0 s; MA57 328.5 to 294.9, 498.9 to 462.2 and 408.5 to 381.6 s. DDP gains more the more
batteries there are. MA57 gains 7 to 10% and becomes the fastest Ipopt arm on med3980.

Rule for the campaign: run both libraries for every method, keep every run in `runs.csv`, and
compare the fastest DDP arm with the fastest Ipopt arm. Jobs `*_mkl` add the MKL arms to the cases
first run with OpenBLAS only; the `*_low` and `p34u_144` jobs run all six arms on one node.

## Power-flow start: same numbers, 40 to 75 times faster (2026-12-28)

Both solvers start from one power flow per period. At `T=288` in the campaign it took DDP 23 s on
med3980, 40 s on sf6937, 47 s on large10k and 101 s on P34U, and Ipopt 36, 62, 80 and 153 s. It is
outside the reported solve times of both (`powerflow_init_s` in each log), so no ratio changes.

`loadflow_start.jl` looked every bus up in the data's dictionaries at every sweep. It now reads the
feeder into plain arrays once and sweeps over those, in the same order of arithmetic. On ieee123,
med2522, med3980, sf6937 and P34U at `T=24` the start is identical to the last bit; measured locally,
old to new: 0.042 to 0.002 s, 1.59 to 0.021 s, 2.39 to 0.031 s, 3.98 to 0.054 s, 10.4 to 0.27 s. Jobs
submitted before this change keep the old code; report their start times as such.

## Fewer batteries and PV units on P34U (2026-12-29)

How does the speedup change with the number of batteries? Asked by the user: P34U with batteries and PV on 5%
and 2.5% of the buses instead of 10%. `lower_penetration_decks.py` writes the two decks,
`smartds_p34u_xf_common_der5_1ph` and `smartds_p34u_xf_common_der2p5_1ph`:

| Deck | Batteries | PV units | Buses with both | Battery fleet | PV fleet |
|---|---:|---:|---:|---:|---:|
| full (10%) | 1,496 | 1,496 | 499 | 40% of load | 40% |
| 5% | 748 | 748 | 250 | 19.9% | 21.1% |
| 2.5% | 374 | 374 | 125 | 10.4% | 11.5% |

The units kept are the full deck's with their ratings, chosen by one random order (seed 2034) in each of three
groups (both, battery only, PV only), so the 2.5% units are among the 5% ones. Network, loads, capacitors, gamma and
C_B are the full deck's. Runs: `campaign_job.sh` as for the campaign (all six arms, two repeats, `T` = 24, 96, 144
and 288), folder `~/kamiak_jobs/penetration_dec29` on Kamiak, collected with
`python kamiak/collect_lossy_campaign.py <copy> penetration_dec29`.

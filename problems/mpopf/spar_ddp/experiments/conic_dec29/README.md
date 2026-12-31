# Conic solvers on the campaign's problems (Gurobi 13, Gurobi 14, MOSEK 11)

The reduced model is a convex conic program, so general conic solvers are a natural third comparison beside
Ipopt. They get the same exported data, prices, soft terminal SOC, battery losses and dropped limits as DDP and
Ipopt (`lossy_campaign_dec28`), on the same node type, at tolerance 1e-6, and each solve is followed by both OpenDSS
checks. `conic_job.sh` runs them, `collect_conic.py` writes one row a solve.

## Pilot, 30 December (`pilot/runs.csv`, 36 solves, one repeat, all pass OpenDSS)

Solve time [s]. DDP and Ipopt: campaign medians, each with its faster library (Ipopt also with its faster solver).
Gurobi 14 and MOSEK: best of 8, 16, 32 and 64 threads. Gurobi 13: 16 threads.

| Case | DDP | Ipopt | Gurobi 13 | Gurobi 14 | MOSEK |
|---|---|---|---|---|---|
| med2522, T = 24 | 4.0 | 13.3 | 12.3 | 9.1 | 9.6 |
| med2522, T = 96 | 10.9 | 65.4 | 47.3 | 37.1 | 36.7 |
| large10k, T = 24 | 13.9 | 16.0 | 38.6 | 23.9 | 22.4 |
| large10k, T = 96 | 39.0 | 74.0 | 151.9 | 97.2 | 100.5 |

- DDP is the fastest in all four cases, but on med2522 the conic solvers beat Ipopt. Against the best of all solvers DDP
  is 2.3 and 3.4 times faster on med2522 and 1.2 and 1.9 times on large10k. A ratio to Ipopt alone would overstate it.
- Threads hardly matter: 8 threads are within 5% of the best for MOSEK, and Gurobi varies by up to 31% without a trend. The
  factorization is under a second an iteration (Gurobi's estimate), while an iteration takes 3 to 9 s.
- One repeat, default settings: a pilot, not evidence for the paper.

## Settings (`tuning/runs.csv`, 20 solves at T = 96, 32 threads, one repeat, all pass OpenDSS)

`conic_job.sh` takes named settings as an arm suffix (`gurobi14-t32-xpresolve1`). Solve time [s]:

| Setting | med2522 | large10k |
|---|---|---|
| Gurobi 14, default | 34.7 | 101.3 |
| light presolve | 34.4 | 95.5 |
| no presolve | 32.8 | 234.8 |
| no aggregation | 37.7 | 99.4 |
| stronger scaling | 39.4 | 117.6 |
| homogeneous barrier | 32.4 | 120.8 |
| MOSEK, default | 36.3 | 97.3 |
| no linear-dependency check | 36.8 | 95.5 |
| scaled objective | 33.3 | 117.7 |
| dual form | 62.6 | 193.5 |

- No setting helps on both systems by more than two runs of the same setting differ (light presolve takes the same
  iterations to the same answer as the default). The full set uses the defaults.
- The scaled objective also stops 0.0023% above the others on large10k. MOSEK without presolve was not tried here: on
  ieee123 at T = 24 it stopped 0.012% above the optimum at the same tolerance.
- The time is in the iterations: on large10k presolve and ordering take 15 to 29 s, then MOSEK needs 2.9 s an iteration and
  Gurobi 3 to 9 s.

## Gurobi on sf7k (`tuning_sf7k/runs.csv`, 16 solves at T = 24, 32 threads, one repeat, all pass OpenDSS)

With its defaults Gurobi stalls on sf7k: version 14 is near the answer after about 36 s and stops after 79 s, version 13 ends
as suboptimal after 147 s, 0.06% above the optimum. Eight settings, solve time [s] and objective (Ipopt: 65325.577,
MOSEK in 22 s: 65325.576):

| Setting | Gurobi 14 | objective | Gurobi 13 | objective |
|---|---|---|---|---|
| objective divided by 1000 (`ObjScale`) | 32.3 | 65325.576 | 33.9 | 65325.576 |
| no presolve | 58.7 | 65325.099 | 136.1 | suboptimal |
| no aggregation | 67.7 | 65325.325 | 142.9 | suboptimal |
| stronger scaling | 76.6 | 65325.112 | 164.1 | suboptimal |
| `NumericFocus=1` | 76.6 | 65325.293 | 178.7 | suboptimal |
| light presolve | 76.7 | 65325.293 | 156.6 | suboptimal |
| `NumericFocus=3` | 77.4 | 65325.192 | 131.9 | suboptimal |
| homogeneous barrier | 150.8 | 65324.878 | 271.0 | suboptimal |

Only the scaled objective works, and it works for both versions. It is the one setting added to the full set for Gurobi:
each case is run with and without it (without it only where the default converges) and the faster is reported.

## Full set

Gurobi 13, Gurobi 14 and MOSEK, defaults, 32 threads, two repeats in opposite order, all six systems at T = 24, 96, 144
and 288, whole 64-core node reserved as for DDP and Ipopt. Submitted in two batches, the T = 288 cases of the three
largest systems last.

## Results of the full set (`full/runs.csv`, 220 solves, December 30)

`solvers_table.md` (written by `compare_solvers.py`) has all 24 cases. Gurobi was run with its defaults and with the
objective divided by 1000 (`objscale`), the faster of the two that converges is reported; sf7k at T = 288 and all of sf15k
were run with `objscale` only. MOSEK runs with its defaults.

- DDP (the version with one-by-one closing, `../onebyone_dec30`) is the fastest in all 24 cases. Its lead over the best other
  solver is 1.12 (sf15k, T = 24) to 7.50 (med4k, T = 288).
- The best other solver is Ipopt on large10k and on ieee123 at T = 24, and a conic solver in the other 19 cases. There the
  lead over Ipopt alone overstates DDP's advantage: on sf15k it is 2.1 to 3.1 over Ipopt but 1.1 to 2.3 over MOSEK.
- The DDP version in the paper (pairwise merging only) is slower than MOSEK on sf15k at T = 24 and 96 (91.2 against 50.2 s,
  218.5 against 195.1 s).
- DDP and the conic solvers ran on different nodes of the same type, except sf15k at T = 144, and nodes differ by up to
  20%. Every lead but the one on sf15k at T = 24 is larger than that, so DDP and MOSEK were repeated on one node
  (`same_node/`, job 32348095, two runs each): 44.8 against 49.2 s at T = 24 (lead 1.10) and 113.5 against 187.5 s at
  T = 96 (1.65). DDP is the faster in each run, by a small margin at T = 24.
- All solvers reach the same objective within 0.0011%.
- 214 solves end as OPTIMAL and all 220 pass both OpenDSS checks. The other six are Gurobi 13 with its defaults on sf7k
  (T = 24, 96, 144), which stops as sub-optimal; with `objscale` it converges.
- Memory: MOSEK needs up to 89 GiB and Gurobi 55 GiB (sf15k, T = 288).
- Job 32341801 (sf15k, T = 24 and 96) is not in `runs.csv`: the folder with the source deck was missing on Kamiak, so its
  OpenDSS checks did not run. Job 32345720 repeats it, with checks. `conic_job.sh` and `campaign_job.sh` now stop when a
  file that the deck redirects to is missing.

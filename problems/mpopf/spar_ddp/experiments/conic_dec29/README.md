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

## Full set

Gurobi 13, Gurobi 14 and MOSEK, defaults, 32 threads, two repeats in opposite order, all six systems at T = 24, 96, 144
and 288, whole 64-core node reserved as for DDP and Ipopt. Submitted in two batches, the T = 288 cases of the three
largest systems last.

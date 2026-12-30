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

## Settings

`conic_job.sh` takes named settings as an arm suffix (`gurobi14-t32-xpresolve1`). The tuning runs try presolve off or
light, no aggregation, stronger scaling and the homogeneous barrier for Gurobi, and the dual form, no
linear-dependency check and a scaled objective for MOSEK, on med2522 and large10k at T = 96. MOSEK without presolve is
left out: on ieee123 at T = 24 it stopped 0.012% above the optimum at the same tolerance.

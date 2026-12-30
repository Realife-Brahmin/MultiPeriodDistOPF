# Checks of the finished lossy campaign (29 December 2026)

Three questions a reviewer asks, answered from the saved solutions of `lossy_campaign_dec28` (no new solves):
which limits hold at the optimum, whether the cone relaxation is tight, and whether batteries charge and
discharge at once.

- `limits_at_optimum.jl`, `run_limits.sh`: read every saved DDP solution on Kamiak (job 32338911, one CSV a
  campaign folder in `limits/`; 97 of the 98 DDP solves kept their solution).
- `summarize.py`: joins them with the OpenDSS check of each of the 292 solves into `summary.csv` and writes the
  paper's table; `limits_stop/` and `../scaling_effort_nov16/kamiak/stop_dec29/` hold the reruns described below, and
  they replace the campaign's DDP solves of those two cases. The fictitious line losses computed from the solutions agree with those of the OpenDSS check.

## What it shows

- Voltage limits bind only on med2522 (34 buses in 35 of 288 time-steps). On the other five systems the lowest
  voltage stays above its limit, so those cases test size and batteries, not voltage control.
- Every battery reaches an energy or power limit at some time-step (all but 2 on sf7k and 6 on sf15k).
- The relaxation is tight: at most 0.045% of the line losses are fictitious (med4k, T = 288), and OpenDSS finds the
  same voltages within 2.8e-6 pu.

## DDP stopped one barrier stage early in two cases (rerun and replaced)

At T = 288 on sf7k and sf15k DDP ended with the barrier parameter at 9.1e-7; in the other 22 cases it ended at
1e-7, and Ipopt always ended at 9.1e-8. The point passes the 1e-6 test (complementarity 9.1e-7 and 9.3e-7), but it is
looser: fictitious losses 0.22% and 0.28%, objective 3.0e-5 and 5.1e-5 above Ipopt's. Both were rerun on
30 December with `FILTERDDP_FINAL_BARRIER=1`, which asks for an accepted step at the last barrier value:

| T = 288 | iterations | time [s] | objective above Ipopt's | fictitious losses | PV reactive power within 1% of a limit |
|---|---|---|---|---|---|
| sf7k, before | 46 | 65.6 | 3.0e-5 | 0.221% | 2% |
| sf7k, rerun | 50 | 62.6 | 8.5e-7 | 0.024% | 25% |
| sf15k, before | 43 | 439.4 | 5.1e-5 | 0.282% | 1% |
| sf15k, rerun | 48 | 440.3 | 2.3e-6 | 0.031% | 15% |

Times are medians of the faster library (MKL, two repeats) on another node of the same type; more iterations at the
same or a shorter time is node-to-node variation, not a gain. The rule is on by default in campaign_job.sh.

## Seeing how a solve converges

`plot_convergence.py` draws one or more DDP logs: step length, the three errors and the barrier parameter at every
iteration. Every campaign log has what it needs, so any finished run can be drawn later.

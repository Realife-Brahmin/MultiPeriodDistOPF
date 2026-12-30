# Checks of the finished lossy campaign (29 December 2026)

Three questions a reviewer asks, answered from the saved solutions of `lossy_campaign_dec28` (no new solves):
which limits hold at the optimum, whether the cone relaxation is tight, and whether batteries charge and
discharge at once.

- `limits_at_optimum.jl`, `run_limits.sh`: read every saved DDP solution on Kamiak (job 32338911, one CSV a
  campaign folder in `limits/`; 97 of the 98 DDP solves kept their solution).
- `summarize.py`: joins them with the OpenDSS check of each of the 292 solves into `summary.csv` and writes the
  paper's table. The fictitious line losses computed from the solutions agree with those of the OpenDSS check.

## What it shows

- Voltage limits bind only on med2522 (34 buses in 35 of 288 time-steps). On the other five systems the lowest
  voltage stays above its limit, so those cases test size and batteries, not voltage control.
- Every battery reaches an energy or power limit at some time-step (all but 2 on sf7k and 6 on sf15k).
- The relaxation is tight: at most 0.013% of line losses are fictitious on ieee123, med2522 and large10k.

## DDP stopped one barrier stage early in two cases

At T = 288 on sf7k and sf15k DDP ended with the barrier parameter at 9.1e-7; in the other 22 cases it ended at
1e-7, and Ipopt always ended at 9.1e-8. The point passes the 1e-6 test (complementarity 9.1e-7 and 9.3e-7), but it is
looser: fictitious losses 0.22% and 0.28%, objective 3.0e-5 and 5.1e-5 above Ipopt's. These two entries of the
paper's Table III are to be rerun with `FILTERDDP_FINAL_BARRIER=1`, which also asks for the last barrier stage.

## Seeing how a solve converges

`plot_convergence.py` draws one or more DDP logs: step length, the three errors and the barrier parameter at every
iteration. Every campaign log has what it needs, so any finished run can be drawn later.

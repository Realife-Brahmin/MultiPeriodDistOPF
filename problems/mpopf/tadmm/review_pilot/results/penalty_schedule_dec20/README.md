# Penalty-schedule comparison, large10k T=96, Ipopt/MA57, 16 tADMM workers

Kamiak campaign: `~/kamiak_jobs/penalty_schedule_dec20` (copy of the Dec 13 frozen Table VI source,
checked against `experiment.sha256`; no source change). Job scripts are copies of the frozen
large10k T96 script (job 31919839) with 16 workers; only the variables below differ.
Centralized solve skipped (`SC_REFERENCE` = published centralized objective 2650707.256123663).
rho0 = 2 x rho_unit = 143.988 (Eq. 30, unrounded) in every run. Max 1000 iterations, 16 h job limit.
The driver runs the whole tADMM solve twice (warm-up, then timed); the table uses the timed pass.

| Run | SC_RHO | SC_BALANCE (mu) | SC_BALANCE_STEP (tau) |
|---|---|---|---|
| published | 2:0.0625:20 (20-iteration geometric ramp to 4.4996, then balancing) | 2 | 1.5 |
| fixed | 2 (no ramp) | 0 (off: rho = rho0 every iteration) | - |
| rb_mu2_tau1.5 | 2 | 2 | 1.5 |
| rb_mu10_tau2 | 2 | 10 | 2 |

Common: SC_ETA=0.95, SC_SCD_LOSS_ALPHA=0.001, eps_pri=1e-5, eps_dual=1e-3, SC_REFUSE_RHO=4
(a refused repair raises the penalty floor 4x in the balancing runs; in the fixed run rho is reset to
rho0 every iteration), SC_REPAIR_MAX_ITER=3000, screening substation,vupper,ell, C_B profile july.
Summary: `penalty_schedule_summary.py` (in review_pilot/).

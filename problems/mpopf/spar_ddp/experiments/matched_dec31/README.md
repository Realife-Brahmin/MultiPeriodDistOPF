# DDP and Ipopt of every case on one node (2026-12-31)

DDP with the backward pass that picks the faster way (`ddp-auto-b5-mkl`), MA57 with MKL and MA97 with OpenBLAS, each
the faster library of its solver in the December 28 campaign (within 1.4%). All three in one job, two repeats in
opposite order, `campaign_job.sh` of `../scaling_effort_nov16/kamiak/`. Kamiak folder `matched_dec31`.

- `runs.csv`: 216 solves, one row each, by `collect_lossy_campaign.py`. All converge and pass both OpenDSS checks.
- `tree_runs.csv`, `tree_table.md` (`tree_table.py`): feeder tree against UMFPACK at T = 96. The gain now grows with the
  network, from 1.2 on ieee123 to 6.0 on sf15k. With the rounds only it was 3.8 on large10k and 3.9 on sf15k.

Three jobs were preempted and started again from the beginning (32353579 twice, 32353580 and 32353582 once). Only the
last, complete attempt counts; `summary_all_attempts.txt` beside `summary.txt` keeps the others.

## One node is slower

cn152 ran sf7k, large10k and the two smaller fleets of sf15k at T = 288. Against earlier runs on other nodes, DDP takes
18% longer there on sf7k and large10k at T = 288 (Ipopt 4% and 13%), and nothing at T = 24. The extra time is in
the steps in which all 63 workers compute at once, not in the serial recursion. No other process runs on the node.
The first attempts of 32353579 (748 batteries, T = 288) show the same: DDP 254 s on cn151, 275 s on cn146, and 327 and
308 s on cn152, with Ipopt at 1,302 to 1,489 s.

So a ratio depends on the node even when both solvers share it. The cases that were not on cn142 are being repeated
there (32354637, 32354638, 32354640, 32354641, 32354642, 32354644), so that all numbers come from one node. cn142 was
chosen because most cases had already run there.

# Closing the periods one by one (December 30, 2026)

The merges close T periods in about log2(T) rounds, on few cores each. The alternative tested here is the ordinary
backward recursion for the same step: one worker closes the periods from the last to the first and its dense algebra
runs on the cores of the other workers, which wait at that point. A closing takes about 2.33 n^3 operations against
6.33 n^3 for a merge (n batteries), and there are T of them. Steps 1 and 3 stay one period per worker.
`FILTERDDP_PROCS_ONEBYONE` in `examples/power_system/procs_pass.jl`: 0 merges, 1 one by one, `auto` the first pass
with merges, the second one by one, and the faster of the two from then on.

- `first_tests.csv`: one run each, Kamiak, 64 cores of a Xeon Gold 6438(I)Y+; every solve followed by both OpenDSS
  checks. `ddp-mkl` is the version of the paper's tables. The first two jobs (`ddp-o16`, `ddp-o32`: at most 16 or 32
  threads) ran before the threads were kept awake between calls and the sum was threaded. Compare within a job:
  nodes differ by up to 15%. Job 32341739 was ended after two arms, once the improved version was ready.
- `closing/`: time of one closing by part, thread count and wake time (`closing.txt`).
- `collect_onebyone.py` makes the CSV from `logs/`.

| T | sf15k, merges | sf15k, auto | large10k, merges | large10k, auto | sf7k, merges | sf7k, auto |
|---|---|---|---|---|---|---|
| 24 | 90.6 | 45.7 | 13.8 | 8.2 | 9.1 | 7.9 |
| 96 | 248.6 | 131.8 | 38.3 | 26.4 | 25.1 | 25.0 (merges taken) |
| 288 | 440.3 | 352.6 | 98.5 | 92.1 | 64.4 | 65.1 (merges taken) |

Seconds, both columns of a pair on the same node. Iterations and objectives are the same in every pair.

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
- `repeats.csv`: `ddp-auto-b5-mkl`, two runs each, all six systems at T=24, 96, 144 and 288 (jobs 32345614 to
  32345620). All 48 pass both OpenDSS checks.
- `compare.py` sets the repeats against the times behind the paper's Table IV (`repeats_table.md`). It stops if an
  iteration count differs or an objective differs by more than 1e-12.
- `closing/`: time of one closing by part, thread count and wake time (`closing.txt`).
- `collect_onebyone.py` makes the CSV from `logs/`.

| T | sf15k, merges | sf15k, auto | large10k, merges | large10k, auto | sf7k, merges | sf7k, auto |
|---|---|---|---|---|---|---|
| 24 | 90.6 | 45.7 | 13.8 | 8.2 | 9.1 | 7.9 |
| 96 | 248.6 | 131.8 | 38.3 | 26.4 | 25.1 | 25.0 (merges taken) |
| 288 | 440.3 | 352.6 | 98.5 | 92.1 | 64.4 | 65.1 (merges taken) |

Seconds, both columns of a pair on the same node. Iterations and objectives are the same in every pair.

## Two-repeat runs

| system | T | DDP, paper (s) | DDP, new (s) | change | Ipopt (s) | lead, paper | lead, new | closing taken |
|---|---|---|---|---|---|---|---|---|
| ieee123 | 24 | 0.27 | 0.24 | -10% | 0.33 | 1.22 | 1.36 | onebyone |
| ieee123 | 96 | 0.93 | 0.77 | -17% | 1.39 | 1.49 | 1.81 | onebyone |
| ieee123 | 144 | 1.19 | 1.06 | -11% | 2.19 | 1.84 | 2.06 | onebyone |
| ieee123 | 288 | 2.07 | 2.10 | +2% | 4.36 | 2.11 | 2.08 | onebyone |
| med2522 | 24 | 4.00 | 3.94 | -2% | 13.27 | 3.32 | 3.37 | merges |
| med2522 | 96 | 10.92 | 10.90 | -0% | 65.41 | 5.99 | 6.00 | merges |
| med2522 | 144 | 15.87 | 16.04 | +1% | 105.71 | 6.66 | 6.59 | merges |
| med2522 | 288 | 29.87 | 30.88 | +3% | 243.75 | 8.16 | 7.89 | merges |
| med4k | 24 | 4.47 | 4.32 | -3% | 20.41 | 4.56 | 4.72 | onebyone |
| med4k | 96 | 11.24 | 11.37 | +1% | 81.06 | 7.21 | 7.13 | merges |
| med4k | 144 | 17.95 | 18.03 | +0% | 123.64 | 6.89 | 6.86 | merges |
| med4k | 288 | 29.46 | 29.76 | +1% | 294.93 | 10.01 | 9.91 | merges |
| sf7k | 24 | 9.01 | 8.05 | -11% | 27.97 | 3.11 | 3.48 | onebyone |
| sf7k | 96 | 24.54 | 24.85 | +1% | 140.12 | 5.71 | 5.64 | merges |
| sf7k | 144 | 35.71 | 34.59 | -3% | 211.09 | 5.91 | 6.10 | merges |
| sf7k | 288 | 62.56 | 64.88 | +4% | 448.36 | 7.17 | 6.91 | merges |
| large10k | 24 | 13.88 | 8.41 | -39% | 16.00 | 1.15 | 1.90 | onebyone |
| large10k | 96 | 38.95 | 26.91 | -31% | 73.95 | 1.90 | 2.75 | onebyone |
| large10k | 144 | 49.59 | 41.35 | -17% | 110.03 | 2.22 | 2.66 | onebyone |
| large10k | 288 | 94.37 | 93.99 | -0% | 262.97 | 2.79 | 2.80 | onebyone |
| sf15k | 24 | 91.20 | 44.78 | -51% | 95.37 | 1.05 | 2.13 | onebyone |
| sf15k | 96 | 218.50 | 114.09 | -48% | 349.27 | 1.60 | 3.06 | onebyone |
| sf15k | 144 | 238.85 | 167.58 | -30% | 512.40 | 2.15 | 3.06 | onebyone |
| sf15k | 288 | 440.33 | 352.66 | -20% | 1012.06 | 2.30 | 2.87 | onebyone |

The gain is on the systems with many batteries: sf15k 51% to 20% and large10k 39% to 0%, shrinking with T. A solve
closes T periods one after the other, so this part grows in proportion to T, as Ipopt's time does. The lead over
Ipopt therefore stops growing after T=96 on these two systems (sf15k 3.06, 3.06, 2.87). The merges grow more slowly
with T but start from a much higher cost. On the other systems the choice changes little, within the difference between nodes (up to 20%).
The paper's runs and these were on different nodes; the same-node pairs are in the table above.

## Fewer batteries on sf15k (`penetration/`)

sf15k with batteries and PV on 5% and 2.5% of the buses, two runs each, both versions in the same job (32346165 to
32346168). All 32 solves pass both OpenDSS checks, with the iterations and objectives of `penetration_dec29`.

| batteries on | T = 24 | T = 96 | T = 144 | T = 288 |
|---|---|---|---|---|
| 5% | -21% | -11% | 0% (merges taken) | +1% (merges taken) |
| 2.5% | -2% | +1% (merges taken) | 0% (merges taken) | +3% (merges taken) |

Change of the solve time with `auto` against merges only. With fewer batteries the matrices are smaller, the serial
closing gains less from many cores and the merges win sooner. `penetration/table.md` has the times and the leads over
Ipopt. Job 32346167 was preempted after 10 solves and restarted from the start on another node; only the second
attempt is used. The same version took 55 s at 2.5%, T = 144 in `penetration_dec29` and 66 s here, so compare times
within a job only.

## Code of these runs

The Kamiak folder `v2` says `bc744810+auto`, which is wrong. Its files are those of `stop_dec29/p34u_288` (the paper's
sf15k runs at T=288), with `procs_pass.jl`, `procs_main.jl` and `campaign_job.sh` of `91cedf3d`. Against `91cedf3d` it
has the older `loadflow_start.jl` (same start to the last bit, slower to compute), `sparse_network_ablation.jl` (the
UMFPACK arms only), `terminal_soc_penalty.jl` (no entries for the 5% and 2.5% decks) and `centralized_ipopt_matched.jl`
(not used by DDP). The iterates are the same as in the paper's runs.

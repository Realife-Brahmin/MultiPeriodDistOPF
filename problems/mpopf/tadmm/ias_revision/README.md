# December 2026 IAS revision | numerical records

This directory identifies the source and measurements relevant to manuscript
2026-PSEC-1073. The implementation was frozen for the main benchmark in
December; subsequent commits retain the supplementary sensitivity,
nonconvex and memory experiment records. Previous experiments in
`review_pilot/results/` are historical research records.

## Main comparison

[main_benchmark.csv](main_benchmark.csv) contains the 15 main Ipopt/MA57
benchmark rows, with solve times including measured power-flow initialization.
The speedup is centralized divided by tADMM time, before rounding. Objective
gaps in the CSV are relative differences (fractions; multiply by 100 for
percentages). [ma57_naps_dec13_review.csv](ma57_naps_dec13_review.csv)
preserves the underlying measurement columns, including job and trace
identifiers, worker-count comparisons, MA57 solver-comparison rows, and
the completed nonconvex cases.

| Feeder at T = 288 | Centralized (s) | tADMM (s) | Workers | Iterations | Speedup |
|---|---:|---:|---:|---:|---:|
| ieee123 | 7.2 | 1.6 | 144 | 23 | 4.5 |
| med2522 | 255 | 21 | 144 | 23 | 12.0 |
| large10k | 666 | 93 | 144 | 29 | 7.2 |

These rounded values are from the manuscript. All 15 main cases reached
an accepted dispatch in 22–34 iterations and passed the independent
OpenDSS check. The maximum reported relative objective difference was
0.048% (rounded).

## Supplementary experiments

- [Worker peak memory measurements](ma57_worker_peak_dec19.csv), from
  the separate memory measurement campaign. [Campaign records](../review_pilot/results/worker_memory_dec19).
- [Starting-penalty sensitivity](../review_pilot/results/rho0_sensitivity_dec17/summary.csv):
  a common initial-penalty rule with multiplier varied across all three feeders.
- [Penalty-schedule comparison](../review_pilot/results/penalty_schedule_dec20/README.md):
  iteration traces and archived job scripts on large10k at T = 96.
- [Centralized nonconvex long-horizon run](../review_pilot/results/nonconvex_central_dec17):
  logs for the additional centralized large10k T = 288 benchmark.

## Source and measurement scope

- The implementation reference commit is
  [`1a8b57a4`](https://github.com/Realife-Brahmin/MultiPeriodDistOPF/tree/1a8b57a44588b2de5d41bac8ef8330f855e78781).
- The pre-documentation December campaign record is
  [`248ef015`](https://github.com/Realife-Brahmin/MultiPeriodDistOPF/tree/248ef015219683cadebd534344c5d33081ed96c5).
- The released source includes the shared network parser, adapted OpenDSS
  decks, model builders, worker coordination, benchmark scripts and
  OpenDSS validator. The committed measurement extracts retain available
  run identifiers and hashes. Some full-sized original Slurm outputs and
  serialized input files were retained on the compute facility rather than
  in Git.
- Timings are measured wall-clock results on the reported hardware.
  Recorded job scripts use site-specific paths and an external MA57
  installation; local usage instructions are in the
  [tADMM README](../README.md).
- The July tag preserves a different formulation and experimental protocol.
  Use the December release for this revised study.

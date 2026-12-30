# Battery merges on a GPU, and time-steps closed one by one (2026-12-29)

Kernel timings only, on synthetic matrices of the real shape; no DDP solve was run with either idea.

- `merge_bench.jl`: one merge, and a whole backward pass that closes the T time-steps one by one, on
  one H100 (PCIe). `merge_cpu.jl`: the same two kernels on the CPU, with OpenBLAS and MKL.
- `results/h100_32339016`: H100 and 1 and 8 cores of its node (Xeon 8460Y+, shared with other jobs).
  `results/cpu32_32339201`: 8, 16 and 32 cores of a campaign-type node (Xeon 6438Y+, 32 of its 64 cores).
- The GPU agrees with the CPU to 4e-15 (relative) for one merge and for a pass of 24 time-steps.

Median time of one closing or merge [ms], MKL on the CPU:

| batteries | merge, 8 cores | merge, H100 with transfers | closing, 8 cores | closing, 32 cores | closing, H100 with transfers |
|---|---|---|---|---|---|
| 506 | 3.85 | 1.71 | 1.84 | 1.41 | 1.11 |
| 1,020 | 21.2 | 4.33 | 9.54 | 5.76 | 2.69 |
| 1,496 | 54.0 | 7.55 | 23.7 | 13.4 | 4.50 |

The two 8-core columns come from different nodes. The last column is a pass divided by its time-steps.

Merging time per pass in the campaign of 2026-12-28 (`rounds_s`, DDP with MKL, 63 workers), against
T closings one by one, computed as T times the time of one closing [s]:

| system | T | campaign | 32 cores | H100 |
|---|---|---|---|---|
| sf7k | 24 / 96 / 144 / 288 | 0.058 / 0.141 / 0.167 / 0.235 | 0.034 / 0.135 / 0.203 / 0.406 | 0.027 / 0.107 / 0.161 / 0.321 |
| large10k | 24 / 96 / 144 / 288 | 0.360 / 0.977 / 0.985 / 1.476 | 0.138 / 0.553 / 0.829 / 1.659 | 0.065 / 0.258 / 0.388 / 0.775 |
| sf15k | 24 / 96 / 144 / 288 | 1.072 / 2.838 / 2.677 / 4.434 | 0.321 / 1.284 / 1.925 / 3.851 | 0.108 / 0.432 / 0.648 / 1.296 |

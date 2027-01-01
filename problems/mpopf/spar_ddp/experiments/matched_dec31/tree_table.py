"""Feeder tree against UMFPACK at T=96, both with the backward pass that picks the faster way: python tree_table.py

Reads the tree_* logs beside this file and writes tree_runs.csv and tree_table.md. Own time-steps (step1_s), backward
recursion or rounds (rounds_s): sums over all backward passes of the solve.
"""
import csv, gzip, re
from pathlib import Path
from statistics import median

here, rows = Path(__file__).parent, []
ORDER = ("ieee123", "med2522", "med4k", "sf7k", "large10k", "sf15k")
for s in ORDER:
    d = here / f"tree_{s}"; summary = (d / "summary.txt").read_text()
    for m in re.finditer(r"END T=96 arm=(\S+) repeat=(\d) .*?solve complete: ([\d.]+) s, iterations=(\d+), status=0 .*?execution=(\w+)", summary):
        arm, rep, t, it, check = m.groups()
        log = gzip.open(next(d.glob(f"fddp_*_{arm}_r{rep}.log.gz")), "rt", errors="replace").read()
        log = log[[x.start() for x in re.finditer("FILTERDDP_PROCS_PASS iteration=0 ", log)][-1]:]
        part = lambda k: sum(map(float, re.findall(rf"FILTERDDP_PROCS_PASS .*? {k}=([\d.]+)", log)))
        pair = (d / f"pair_T96_{arm}_r{rep}.txt").read_text().splitlines()[0] if "umf" in arm else ""
        assert check == "pass" and (not pair or pair.startswith("TREE_ABLATION_PAIR_PASS")), (s, arm, rep)
        rows.append(dict(system=s, arm=arm, repeat=rep, time_s=t, iterations=it, own_s=f"{part('step1_s'):.3f}", backward_s=f"{part('rounds_s'):.3f}",
                         node=re.search(r"^(cn\d+)", (d / "hardware.txt").read_text(), re.M)[1],
                         pair_difference=max(map(float, re.findall(r"max_relative_[xu]=(\S+)", pair)), default="")))
assert len(rows) == 24
with open(here / "tree_runs.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
out = ["| System | Tree [s] | UMFPACK [s] | Ratio | Own time-steps [s] | Ratio | Backward recursion [s] | Share of the tree's solve |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
for s in ORDER:
    med = lambda u, k: median(float(r[k]) for r in rows if r["system"] == s and ("umf" in r["arm"]) == u)
    t, g = (med(u, "time_s") for u in (False, True)); a, b = (med(u, "own_s") for u in (False, True)); x, y = (med(u, "backward_s") for u in (False, True))
    out.append(f"| {s} | {t:.2f} | {g:.2f} | {g/t:.2f} | {a:.1f} / {b:.1f} | {b/a:.1f} | {x:.1f} / {y:.1f} | {100*x/t:.0f}% |")
out.append(f"\nLargest relative difference between the two trajectories: {max(float(r['pair_difference'] or 0) for r in rows):.1e}.")
(here / "tree_table.md").write_text("\n".join(out) + "\n", newline="\n"); print("\n".join(out))

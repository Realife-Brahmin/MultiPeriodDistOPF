"""python collect_onebyone.py <folder of job folders> <out.csv>: one row per solve, from the job summaries and the solver logs.
A job that Slurm preempted and restarted repeats its first solve in the summary: only the last attempt counts, the logs are its."""
import csv, glob, os, re, sys
src, out = sys.argv[1], sys.argv[2]
rows = []
for s in sorted(glob.glob(os.path.join(src, "*", "summary.txt"))):
    d = os.path.dirname(s); job, system = os.path.basename(d).split("_", 1)
    node = re.search(r"\bcn\d+", open(os.path.join(d, "hardware.txt")).read())
    lines = open(s).read().splitlines(); first = lines[0].rsplit(" ", 1)[0] + " "             # BEGIN line without its time
    for line in lines[max(i for i, l in enumerate(lines) if l.startswith(first)):]:
        m = re.match(r"END T=(\d+) arm=(\S+) repeat=(\d+) wall=(\d+)s", line)
        if not m: continue
        T, arm, rep, wall = m.groups()
        g = lambda p: (re.search(p, line) or [None, ""])[1]
        r = dict(system=system, T=T, arm=arm, repeat=rep, job=job, node=node[0] if node else "", solve_s=g(r"solve complete: ([\d.]+)"),
                 iterations=g(r"iterations=(\d+)"), status=g(r"status=(-?\d+)"), objective=g(r"objective=([\d.eE+-]+)"),
                 equality_residual=g(r"max_equality_residual=([\d.eE+-]+)"), end_mu=g(r"end mu=([\d.eE+-]+)"),
                 below_limit=g(r"below limit: (\d+)"), above_limit=g(r"above limit: (\d+)"), replay=g(r"execution=(\w+)"), wall_s=wall)
        sums = dict.fromkeys(("start_s", "step1_s", "rounds_s", "step3_s"), 0.0); passes = 0; choice = ("", "", "")
        for f in glob.glob(os.path.join(d, f"fddp_*_T{T}_*_{job}_{arm}_r{rep}.log")):
            for l in open(f, errors="replace"):
                c = re.search(r"PROCS_CHOICE merges_s=(\S+) onebyone_s=(\S+) taken=(\w+)", l)
                if c: choice = c.groups()
                if "FILTERDDP_PROCS_PASS" in l:
                    passes += 1
                    for k in sums: sums[k] += float(re.search(rf"\b{k}=([\d.]+)", l)[1])
        r.update({k: f"{v:.2f}" for k, v in sums.items()}, passes=passes, trial_merges_s=choice[0], trial_onebyone_s=choice[1], taken=choice[2])
        rows.append(r)
rows.sort(key=lambda r: (r["system"], int(r["T"]), r["job"], r["arm"], r["repeat"]))
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
ok = all(r["status"] == "0" and r["replay"] == "pass" and r["below_limit"] == r["above_limit"] == "0" and float(r["end_mu"]) <= 1.001e-7 and r["passes"] for r in rows)
print(len(rows), "solves; all pass:", ok)

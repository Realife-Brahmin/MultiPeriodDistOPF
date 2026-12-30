"""Collect the December 29 tree-elimination runs: python collect_dec29.py <local copy of ~/kamiak_jobs/tree_dec29>

Writes kamiak_dec29/runs.csv (one row per solve) and kamiak_dec29/<system>/ (summary, settings, pair checks,
gzipped logs), and prints the ratios: median time with UMFPACK (faster of its two libraries) over median time
with the tree. own_s, merges_s and other_s add up the parts of all backward passes: the workers' own
time-steps (network elimination and the merges inside one worker), the merges between workers, the rest.
"""
import csv, gzip, re, shutil, sys
from pathlib import Path
from statistics import median

SYSTEMS = ["ieee123", "med2522", "med3980", "sf6937", "large10k", "p34u"]
here = Path(__file__).parent / "kamiak_dec29"; src = Path(sys.argv[1]); rows = []
for s in SYSTEMS:
    for job in sorted((src / s / "jobs").glob("*")):
        summary = (job / "summary.txt").read_text()
        out = here / s; out.mkdir(parents=True, exist_ok=True)
        for f in job.iterdir():
            if f.suffix == ".log":
                (out / (f.name + ".gz")).write_bytes(gzip.compress(f.read_bytes(), mtime=0))
            elif f.name in ("summary.txt", "settings.txt", "hardware.txt", "inputs.sha256") or f.name.startswith("pair_"):
                shutil.copyfile(f, out / f.name)
        for m in re.finditer(r"END T=(\d+) arm=(\S+) repeat=(\d+) .*?solve complete: ([\d.]+) s, iterations=(\d+), status=(-?\d+)"
                             r".*?objective=(\S+) .*?charge_and_discharge_max_kw=(\S+).*?below limit: (\d+) of \d+ above limit: (\d+) execution=(\w+)", summary):
            T, arm, rep, t, it, status, obj, simul, low, high, check = m.groups()
            pair = "" if arm == "ddp-mkl" else re.search(rf"PAIR T={T} arm={arm} repeat={rep} (\S+)", summary)
            log = next(job.glob(f"fddp_*_{arm}_r{rep}.log")).read_text(errors="replace")
            part = lambda k: sum(map(float, re.findall(rf"FILTERDDP_PROCS_PASS .*? {k}=([\d.]+)", log)))
            own, merges, total = part("step1_s"), part("rounds_s"), part("total_s")
            workers = set(re.findall(r"FILTERDDP_PROCS_PASS .*? workers=(\d+)", log)); assert len(workers) == 1, (job, workers)
            rows.append(dict(system=s, T=T, arm=arm, repeat=rep, workers=workers.pop(), time_s=t, iterations=it, status=status, objective=obj,
                             simultaneous_kw=simul, below=low, above=high, opendss=check, pair=pair and pair[1],
                             own_s=f"{own:.3f}", merges_s=f"{merges:.3f}", other_s=f"{total - own - merges:.3f}"))
with open(here / "runs.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
bad = [r for r in rows if r["status"] != "0" or r["opendss"] != "pass" or r["below"] != "0" or r["above"] != "0"
       or r["pair"] not in ("", "TREE_ABLATION_PAIR_PASS")]
print(len(rows), "solves, not passing:", bad or "none")
for s in SYSTEMS:
    R = [r for r in rows if r["system"] == s]
    med = lambda arm, k="time_s": median(float(r[k]) for r in R if r["arm"] == arm)
    arms = {r["arm"] for r in R}
    if len(arms) < 3 or any(sum(r["arm"] == a for r in R) < 2 for a in arms): print(s, "not complete:", len(R), "of 6"); continue
    g = min(("ddp-umf", "ddp-umf-mkl"), key=med)
    print(f"{s:9s} tree {med('ddp-mkl'):7.2f} s  {g:11s} {med(g):7.2f} s  ratio {med(g) / med('ddp-mkl'):.2f} | tree, umfpack: "
          + "  ".join(f"{k} {med('ddp-mkl', k):.1f}, {med(g, k):.1f}" for k in ("own_s", "merges_s", "other_s"))
          + f" | iterations {sorted({r['iterations'] for r in R})}, objectives {len({r['objective'][:14] for r in R})}")

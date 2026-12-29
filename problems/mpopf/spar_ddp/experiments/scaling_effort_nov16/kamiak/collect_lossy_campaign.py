"""One row per finished solve of the lossy campaign: DDP, MA57 and MA97 each kept in full
(the faster of the two Ipopt solvers is picked only when a table is made, never here).

    python collect_lossy_campaign.py <copy of ~/kamiak_jobs/lossy_campaign_dec28>
Archives the logs of finished solves (gzipped) in lossy_campaign_dec28/<job>/ and writes
lossy_campaign_dec28/runs.csv. Safe to run again while jobs are still going.
"""
import csv, gzip, re, statistics, sys
from collections import defaultdict
from pathlib import Path

src, out = Path(sys.argv[1]), Path(__file__).resolve().parent / "lossy_campaign_dec28"
rows = []
for job in sorted(src.glob("*/jobs/*/summary.txt")):
    d, name = job.parent, job.parents[2].name
    jobid, system = d.name.split("_", 1)
    commit = (job.parents[2] / "base_commit.txt").read_text().strip()
    done = set()
    for line in job.read_text(errors="ignore").splitlines():
        m = re.match(r"END T=(\d+) arm=(\S+) repeat=(\d+) wall=(\d+)s \| (.*)", line)
        if not m: continue
        T, arm, rep, wall, rest = m.groups()
        get = lambda *ps: next((x[1] for p in ps if (x := re.search(p, rest))), "")
        done.add((f"T{T}", arm, f"r{rep}"))
        rows.append(dict(system=system, T=int(T), solver=arm, repeat=int(rep),
                         full_s=get(r"solve complete: ([0-9.]+) s", r"solve_time_s=([0-9.]+)"),
                         iterations=get(r"iterations=(\d+)"), status=get(r"status=(\w+)"),
                         objective=get(r"objective=([0-9.]+)"), below_limit=get(r"below limit: (\d+)"),
                         above_limit=get(r"above limit: (\d+)"), replay=get(r"execution=(\w+)") or "MISSING",
                         wall_s=wall, job=name, jobid=jobid, commit=commit[:8]))
    dest = out / name; dest.mkdir(parents=True, exist_ok=True)
    (dest / "base_commit.txt").write_text(commit + "\n")
    for f in d.iterdir():
        r = re.search(r"_((?:ddp|ma57|ma97)(?:-[a-z0-9]+)?)_(r\d+)", f.name)
        if r:                                              # a solve's own file: only once that solve has ended
            t = re.search(r"_(T\d+)_", f.name)
            if not any(a == r[1] and p == r[2] and (t is None or t[1] == q) for q, a, p in done): continue
        if f.suffix == ".log":
            (dest / (f.name + ".gz")).write_bytes(gzip.compress(f.read_bytes(), 9, mtime=0))
        elif f.is_file():
            (dest / f.name).write_bytes(f.read_bytes())
rows.sort(key=lambda r: (r["system"], r["T"], r["solver"], r["repeat"]))
with open(out / "runs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
med = defaultdict(list)
for r in rows: med[r["system"], r["T"], r["solver"]].append(float(r["full_s"]))
ARMS = ("ddp", "ddp-mkl", "ma57", "ma57-mkl", "ma97", "ma97-mkl")
for s, T in sorted({k[:2] for k in med}):                  # medians; ratio: fastest Ipopt over fastest DDP
    v = {a: statistics.median(med[s, T, a]) for a in ARMS if (s, T, a) in med}
    ddp, ip = ([x for a, x in v.items() if a.startswith("ddp") == is_ddp] for is_ddp in (True, False))
    print(f"{s:28s} T={T:<4d}", "  ".join(f"{a} {v[a]:.1f} (n={len(med[s, T, a])})" for a in v),
          f" | {min(ip) / min(ddp):.2f}x" if ddp and ip else "")

"""One row per finished solve of conic_job.sh, and its logs gzipped under pilot/.

    python collect_conic.py <copy of ~/kamiak_jobs/conic_dec29> [output folder, default pilot]
"""
import csv, gzip, re, sys
from pathlib import Path

src, out = Path(sys.argv[1]), Path(__file__).resolve().parent / (sys.argv[2] if len(sys.argv) > 2 else "pilot")
rows = []
for s in sorted(src.glob("jobs/*/summary.txt")):
    d = s.parent; jobid, system = d.name.split("_", 1); dest = out / d.name; dest.mkdir(parents=True, exist_ok=True)
    for line in s.read_text().splitlines():
        m = re.match(r"END T=(\d+) arm=(\w+)-t(\d+)(?:-e([\de.-]+?))?(?:-x(\w+))? repeat=(\d+) exit=(\d+) wall=(\d+)s \| (.*)", line)
        if not m: continue
        T, solver, threads, tol, setting, rep, code, wall, rest = m.groups()
        get = lambda p: (re.search(p, rest) or [None, ""])[1]
        rows.append(dict(system=system, T=int(T), solver=solver, threads=int(threads), tol=tol or "1e-6", setting=setting or "default", repeat=int(rep), exit=code,
                         solve_s=get(r"solve_time_s=([\d.]+)"), iterations=get(r"iterations=(\d+)"), status=get(r"status=(\w+)"),
                         objective=get(r"objective=([\d.eE+-]+)"), largest_violation=get(r"largest=([\d.e+-]+)"), version=get(r"solver=([\d.]+)"),
                         peak_mib=get(r"maxrss_mib=([\d.]+)"), below_limit=get(r"below limit: (\d+)"), above_limit=get(r"above limit: (\d+)"),
                         replay=get(r"execution=(\w+)") or "MISSING", wall_s=wall, jobid=jobid))
    for f in d.iterdir():
        if f.suffix == ".log":                             # the licence server's name is not for the archive
            text = re.sub(rb'(TokenServer to value )"[^"]*"', rb'\1"(licence server)"', f.read_bytes())
            (dest / (f.name + ".gz")).write_bytes(gzip.compress(text, 9, mtime=0))
        elif f.is_file(): (dest / f.name).write_bytes(f.read_bytes())
(out / "base_commit.txt").write_bytes((src / "base_commit.txt").read_bytes())
rows.sort(key=lambda r: (r["system"], r["T"], r["solver"], r["threads"], r["setting"], r["repeat"]))
with open(out / "runs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
for r in rows: print(r["system"], r["T"], r["solver"], r["threads"], r["setting"], r["solve_s"], r["iterations"], r["status"], r["replay"], r["peak_mib"])
print(len(rows), "solves; all pass:", all(r["replay"] == "pass" and r["below_limit"] == r["above_limit"] == "0" and r["status"] == "OPTIMAL" for r in rows))

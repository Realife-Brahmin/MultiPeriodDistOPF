"""One row per finished solve of the lossy campaign: DDP, MA57 and MA97 each kept in full
(the faster of the two Ipopt solvers is picked only when a table is made, never here).

    python collect_lossy_campaign.py <copy of ~/kamiak_jobs/lossy_campaign_dec28> [folder]
Archives the logs of finished solves (gzipped) in lossy_campaign_dec28/<job>/ and writes
lossy_campaign_dec28/runs.csv. Safe to run again while jobs are still going. [folder] is another
name in place of lossy_campaign_dec28, for runs of the same kind (penetration_dec29, stop_dec29).
near_s, near_iteration: first iterate within 0.1% of MA97's final objective with the original
model's residual within 1e-6 (ieee123) or 1e-5 (campaign_score.py's rule and clocks).
original_residual: at the end. peak_mib: Ipopt's process, or DDP's largest worker; DDP's
coordinator is in coordinator_mib. Peaks cover the whole process life, warm-up included.
workers: DDP's worker processes as its own log reports them at every pass (the coordinator is one
more process); empty for Ipopt, which is one process on one thread.
"""
import csv, gzip, re, statistics, sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from solve_records import ddp_records, ipopt_records, read

src, out = Path(sys.argv[1]), Path(__file__).resolve().parent / (sys.argv[2] if len(sys.argv) > 2 else "lossy_campaign_dec28")
rows, records = [], []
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
        ddp = arm.startswith("ddp")
        f = d / (f"fddp_{system}_T{T}_paired_camp_{jobid}_{arm}_r{rep}.log" if ddp else f"ipopt_T{T}_{arm}_r{rep}.log")
        text = read(f)
        recs, _ = ddp_records(text) if ddp else ipopt_records(text, f.with_name(f.stem + "_internal.log"))
        records.append(recs)
        mem = lambda p: (re.findall(p, text) or [""])[-1]
        workers = sorted(set(re.findall(r"FILTERDDP_PROCS_PASS .*? workers=(\d+)", text)))
        assert len(workers) == (1 if ddp else 0), (f, workers)
        rows.append(dict(system=system, T=int(T), solver=arm, repeat=int(rep),
                         full_s=get(r"solve complete: ([0-9.]+) s", r"solve_time_s=([0-9.]+)"),
                         iterations=get(r"iterations=(\d+)"), status=get(r"status=(\w+)"),
                         objective=get(r"objective=([0-9.]+)"), below_limit=get(r"below limit: (\d+)"),
                         above_limit=get(r"above limit: (\d+)"), replay=get(r"execution=(\w+)") or "MISSING",
                         wall_s=wall, job=name, jobid=jobid, commit=commit[:8] + ("+stop" if "+stop" in commit else ""), near_s="", near_iteration="",
                         original_residual=f"{recs[-1]['original']:.3e}",
                         peak_mib=mem(r"worker_maxrss_mib_max=([\d.]+)" if ddp else r"CENTRAL_IPOPT_MEMORY maxrss_mib=([\d.]+)"),
                         coordinator_mib=mem(r"coordinator_maxrss_mib=([\d.]+)") if ddp else "",
                         workers=workers[0] if ddp else ""))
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
final = {}
for r in rows:                                             # MA97's final objective; until it is in, any Ipopt arm's
    if r["solver"] == "ma97" or (r["solver"][:2] == "ma" and (r["system"], r["T"]) not in final):
        final[r["system"], r["T"]] = float(r["objective"])
for r, recs in zip(rows, records):
    ref, limit = final.get((r["system"], r["T"])), 1e-6 if r["system"] == "ieee123C_1ph" else 1e-5
    hit = ref and next((x for x in recs if x["original"] <= limit and abs(x["objective"] - ref) <= 1e-3 * abs(ref)), None)
    if hit: r["near_s"], r["near_iteration"] = f"{hit['seconds']:.3f}", hit["iteration"]
rows.sort(key=lambda r: (r["system"], r["T"], r["solver"], r["repeat"]))
with open(out / "runs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
ARMS = ("ddp", "ddp-mkl", "ma57", "ma57-mkl", "ma97", "ma97-mkl")
for column, title in (("full_s", "Full convergence (1e-6)"), ("near_s", "Within 0.1%")):
    med = defaultdict(list)
    for r in rows:
        if r[column] != "": med[r["system"], r["T"], r["solver"]].append(float(r[column]))
    print(f"\n{title}: medians in s (runs) | fastest Ipopt over fastest DDP")
    for s, T in sorted({k[:2] for k in med}):
        v = {a: statistics.median(med[s, T, a]) for a in ARMS if (s, T, a) in med}
        ddp, ip = ([x for a, x in v.items() if a.startswith("ddp") == is_ddp] for is_ddp in (True, False))
        print(f"{s:34s} T={T:<4d}", "  ".join(f"{a} {v[a]:.1f} ({len(med[s, T, a])})" for a in v),
              f" | {min(ip) / min(ddp):.2f}x" if ddp and ip else "")

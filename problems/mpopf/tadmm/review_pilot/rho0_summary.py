#!/usr/bin/env python3
"""Starting-penalty sensitivity (Eq. 30, k = 1, 2, 4) on the frozen Table VI setup: one row per run.
usage: rho0_summary.py <run dir> [<run dir> ...] > table.csv
Columns: actual rho0 (trace, iteration 1), penalty at the ramp end (iteration ramp+1), first
iteration meeting both residual tests (r_rms <= eps_pri and s_rel <= eps_dual, timed trace),
accepted iteration, repair attempts, optimization time, objective gap and violation (timed
phase), maximum cone slack of the tADMM dispatch (binding.csv, pu^2), and the maximum OpenDSS
SOC disagreement, |SOC_engine - SOC_opf| in percent of the battery's own energy rating."""
import csv, gzip, re, sys
from pathlib import Path

EPS_PRI, EPS_DUAL, RAMP = 1e-5, 1e-3, 20

def pairs(line):
    return dict(m.groups() for m in re.finditer(r"(\w+)=(\S+)", line))

w = csv.writer(sys.stdout)
w.writerow(["run", "host", "rho_first", "rho_ramp_end", "first_both_tests", "accepted_iteration", "repair_attempts",
            "optimization_s", "gap", "violation", "cone_max_slack_pu2", "opendss_pass", "max_soc_disagreement_pct",
            "repair_log"])
for arg in sys.argv[1:]:
    d = Path(arg)
    log = (d / "solve.log").read_text(errors="replace") if (d / "solve.log").exists() else ""
    host = pairs(next((l for l in log.splitlines() if l.startswith("SC_HOST")), "")).get("host", "")
    done = pairs(next((l for l in log.splitlines() if l.startswith("SC_LEAN_DONE phase=timed")), ""))
    repairs = [l.split(" ", 1)[1] for l in log.splitlines() if l.startswith(("SC_REPAIR_ATTEMPT", "SC_REPAIR_NO"))]
    first = ramp_end = both = ""
    tr = d / "lean_trace_timed.csv"
    if tr.exists():
        rows = list(csv.DictReader(tr.open()))
        if rows:
            first = rows[0]["rho"]
            ramp_end = next((r["rho"] for r in rows if int(r["iteration"]) == RAMP + 1), "")
            both = next((r["iteration"] for r in rows
                         if float(r["r_rms"]) <= EPS_PRI and float(r["s_relative"]) <= EPS_DUAL), "none")
    cone = ""
    if (d / "binding.csv").exists():
        cone = next((r["cone_max_gap"] for r in csv.DictReader((d / "binding.csv").open()) if r["dispatch"] == "converged"), "")
    dss = soc = ""
    s = d / "converged_sequential" / "summary.toml"
    if s.exists():
        rep = {k: v.strip('"') for k, v in (l.split(" = ", 1) for l in s.read_text().splitlines() if " = " in l)}
        dss = rep.get("sequential_schedule_pass", "")
        with gzip.open(s.parent / "battery.csv.gz", "rt") as f:
            soc = max((abs(float(r["SOC_engine_percent"]) - float(r["SOC_opf_percent"])) for r in csv.DictReader(f)), default=0.0)
    w.writerow([d.name, host, first, ramp_end, both, done.get("iterations", "not converged"), done.get("repair_attempts", ""),
                done.get("algorithm_s", ""), done.get("gap", ""), done.get("violation", ""), cone, dss, soc, " | ".join(repairs)])

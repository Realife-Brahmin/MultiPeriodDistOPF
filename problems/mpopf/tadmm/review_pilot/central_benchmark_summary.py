#!/usr/bin/env python3
"""Summarize one kamiak_central_benchmark.sh run: medians of the timed reps per configuration,
the warm-up apart, solution accuracy against the original model, and the OpenDSS replay.
usage: central_benchmark_summary.py <run dir>   -> summary.csv, summary.md in that folder."""
import csv, os, re, statistics, sys

out = sys.argv[1]
arms = [a for a in sorted(os.listdir(out)) if os.path.isfile(os.path.join(out, a, "bench.csv"))]
order = ["ipopt_scr", "ipopt_full", "msk_fast_t1", "msk_fast_t64", "msk_mid_t1", "msk_mid_t64",
         "msk_tight_t1", "msk_tight_t64", "msk_fast_t64_scr", "msk_tight_t64_scr"]
arms.sort(key=lambda a: order.index(a) if a in order else 99)

def f(x):
    try: return float(x)
    except ValueError: return float("nan")

rows = {}
for a in arms:
    with open(os.path.join(out, a, "bench.csv")) as fh:
        rows[a] = list(csv.DictReader(fh))

ref = None   # Ipopt as in the paper, rep 1
if "ipopt_scr" in rows and len(rows["ipopt_scr"]) > 1:
    ref = f(rows["ipopt_scr"][1]["objective"])
# best certified lower bound: largest MOSEK dual objective among OPTIMAL tight runs
lbs = [f(r["solver_dual_objective"]) for a in arms if a.startswith("msk_tight") for r in rows[a][1:]
       if r["status"] == "OPTIMAL"]
lb = max([x for x in lbs if x == x], default=float("nan"))

def opendss(a):
    p = os.path.join(out, a, "central_opendss.log")
    if not os.path.isfile(p): return "missing"
    m = re.findall(r"SEQUENTIAL_DSS .*pass=(\w+)", open(p).read())
    return m[-1] if m else "no result"

keys = ["arm", "reps", "status", "iterations", "median_wall_s", "min_wall_s", "max_wall_s", "median_solver_s",
        "median_build_s", "warmup_wall_s", "warmup_build_s", "objective", "rel_obj_vs_ipopt_scr", "rel_obj_vs_mosek_lb",
        "flow_eq_kw", "battery_dyn_kwh", "v_bound_pu2", "ps_bound_kw", "pb_bound_kw", "soc_bound_kwh",
        "soc_integrated_bound_kwh", "q_der_bound_kvar", "cone_violation", "cone_violation_rel", "cone_slack_max",
        "cone_slack_rel_max", "cone_slack_loss_kwh", "cone_slack_max_kw", "original_primal", "identical_reps",
        "opendss_pass", "maxrss_gb"]
summ = []
for a in arms:
    r = rows[a]; w = r[0]; t = r[1:]
    if not t: continue
    walls = [f(x["wall_s"]) for x in t]; first = t[0]
    obj = f(first["objective"])
    s = {"arm": a, "reps": len(t), "status": "/".join(sorted({x["status"] for x in t})),
         "iterations": "/".join(sorted({x["iterations"] for x in t})),
         "median_wall_s": statistics.median(walls), "min_wall_s": min(walls), "max_wall_s": max(walls),
         "median_solver_s": statistics.median([f(x["solver_s"]) for x in t]),
         "median_build_s": statistics.median([f(x["build_s"]) for x in t]),
         "warmup_wall_s": f(w["wall_s"]), "warmup_build_s": f(w["build_s"]), "objective": obj,
         "rel_obj_vs_ipopt_scr": (obj - ref) / abs(ref) if ref else float("nan"),
         "rel_obj_vs_mosek_lb": (obj - lb) / abs(lb) if lb == lb else float("nan"),
         "identical_reps": len({x["dispatch_sha256"] for x in t}) == 1,
         "opendss_pass": opendss(a), "maxrss_gb": f(t[-1]["maxrss_gb"])}
    for k in keys:
        if k not in s: s[k] = max(f(x[k]) for x in t)   # worst over the timed reps
    summ.append(s)

with open(os.path.join(out, "summary.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); [wr.writerow(s) for s in summ]

def g(x, fmt=".3g"):
    return format(x, fmt) if isinstance(x, float) else str(x)
with open(os.path.join(out, "summary.md"), "w") as fh:
    fh.write(f"# {os.path.basename(out)}\n\nIpopt (paper setup) objective {ref!r}; best MOSEK dual bound {lb!r}.\n\n")
    cols = ["arm", "status", "iterations", "median_wall_s", "median_solver_s", "median_build_s", "warmup_wall_s",
            "rel_obj_vs_ipopt_scr", "rel_obj_vs_mosek_lb", "flow_eq_kw", "battery_dyn_kwh", "v_bound_pu2",
            "cone_violation", "cone_slack_max", "cone_slack_loss_kwh", "identical_reps", "opendss_pass"]
    fh.write("| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n")
    for s in summ: fh.write("| " + " | ".join(g(s[c]) for c in cols) + " |\n")
print(open(os.path.join(out, "summary.md")).read())

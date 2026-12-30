"""Limits that hold at the optimum and tightness of the relaxation, one row a system and horizon.

    python summarize.py <campaign folder>[,<rerun folder>] <limits folder>[,<limits of the reruns>] [table.tex]

In the paper: ../scaling_effort_nov16/kamiak/lossy_campaign_dec28,../scaling_effort_nov16/kamiak/stop_dec29
and limits,limits_stop. A case and method present in the rerun folder replaces the campaign's solves.

Two independent sources: limits_at_optimum.jl reads the saved DDP solutions; the voltage error, import
error and fictitious losses come from the OpenDSS check that followed each of the 292 solves (DDP: its
log files, Ipopt: its output files). Writes summary.csv here and, if asked, the paper's table."""
import collections, csv, glob, gzip, os, re, sys
NAMES = {"ieee123C_1ph": "ieee123", "ieee2522C_1ph": "med2522", "ieee9500xf_common_1ph": "med4k",
         "smartds_p1u_xf_common_1ph": "sf7k", "large10kC_1ph": "large10k", "smartds_p34u_xf_common_1ph": "sf15k"}
camp, limits = sys.argv[1:3]
def add(new, all_):                       # a later folder's cases replace the earlier folder's
    for k, v in new.items(): all_[k] = v
check, jobs = collections.defaultdict(list), []
for folder in camp.split(","):
  files = glob.glob(folder + "/**/parsim_*.log.gz", recursive=True) + glob.glob(folder + "/**/opendss_*.out", recursive=True)
  new = collections.defaultdict(list); jobs.append(set(re.findall(r"_camp_(\d+)_", " ".join(files))))
  for f in files:
    t = (gzip.open if f.endswith("gz") else open)(f, "rt", errors="replace").read()
    c = re.search(r"OPENDSS_CHRONOLOGICAL (\S+) \| (\S+) T=(\d+).*?execution=(\w+)", t)
    i = re.search(r"\(([-+\d.]+)%\) \| losses: optimizer ([\d.]+), OpenDSS [\d.]+ kWh, of which not physical ([-\d.]+)", t)
    dv = float(re.search(r"largest difference ([\d.e+-]+) pu", t).group(1))
    bad = re.search(r"below limit: (\d+) of \d+ .*?above limit: (\d+)", t)
    assert c.group(4) == "pass" and bad.group(1) == bad.group(2) == "0", f
    new[c.group(2), int(c.group(3)), "ddp" if "_ddp" in c.group(1) else "ipopt"].append(
        (dv, abs(float(i.group(1))), 100 * float(i.group(3)) / float(i.group(2)), float(i.group(3))))
  add(new, check)
print("OpenDSS records:", sum(map(len, check.values())), "all pass")
sol = collections.defaultdict(list)
for folder, ids in zip(limits.split(","), jobs):
  new = collections.defaultdict(list)
  for f in glob.glob(folder + "/*.csv"):
    for r in csv.DictReader(open(f)):
        if r["run"].split("_")[1] in ids: new[r["system"], int(r["T"])].append(r)   # a rerun's folder also holds copies of older solutions
  add(new, sol)
print("DDP solutions:", sum(map(len, sol.values())))
out = []
for s in NAMES:
    for T in (24, 96, 144, 288):
        rs = sol[s, T]; r = rs[0]
        for q in rs:                       # repeats and libraries must agree on the counts
            for k in ("v_low_1e-4", "v_low_buses", "p_limit_1pct", "e_limit_1pct"):
                assert abs(int(q[k]) - int(r[k])) <= 2 + 0.001 * int(r[k]), (s, T, k, q[k], r[k])
        d, i = check[s, T, "ddp"], check[s, T, "ipopt"]
        fict = max(x[2] for x in d)
        assert abs(float(r["fictitious_kwh"]) - max(x[3] for x in d)) <= 0.02 + 0.01 * max(x[3] for x in d), (s, T)
        pct = lambda k, n: round(100 * int(r[k]) / int(r[n]), 2)
        out.append(dict(system=NAMES[s], T=T, power_pct=pct("p_limit_1pct", "battery_steps"), energy_pct=pct("e_limit_1pct", "battery_steps"),
            batteries_ever_limited=r["batteries_ever_limited"], batteries=r["batteries"], pv_reactive_pct=pct("q_limit_1pct", "pv_steps"),
            buses_at_vmin=r["v_low_buses"], steps_at_vmin=r["v_low_steps"], bus_steps_at_vmin=r["v_low_1e-4"], lowest_v_pu=r["lowest_v"],
            ddp_dv_pu=max(x[0] for x in d), ddp_import_err_pct=max(x[1] for x in d), ddp_fictitious_loss_pct=round(fict, 4),
            ipopt_dv_pu=max(x[0] for x in i), ipopt_fictitious_loss_pct=round(max(x[2] for x in i), 4),
            ddp_overlap_max_kw=max(float(q["overlap_max_kw"]) for q in rs)))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, out[0].keys()); w.writeheader(); w.writerows(out)
for o in out: print(*o.values())
for k in ("ddp_dv_pu", "ddp_import_err_pct", "ddp_fictitious_loss_pct", "ipopt_dv_pu", "ipopt_fictitious_loss_pct", "ddp_overlap_max_kw"):
    print("largest", k, max(o[k] for o in out))
if len(sys.argv) > 3:
    rows = "\n".join(f"{o['system']} & {o['power_pct']:.0f} & {o['energy_pct']:.0f} & {o['pv_reactive_pct']:.0f} & {o['buses_at_vmin']} & "
                     f"{float(o['lowest_v_pu']):.3f} & {format(1e6 * o['ddp_dv_pu'], '#.2g').rstrip('.')} & {o['ddp_fictitious_loss_pct']:.3f}\\\\" for o in out if o["T"] == 288)
    open(sys.argv[3], "w", newline="\n").write(r"""% Written by experiments/solution_checks_dec29/summarize.py of the code repository.
\begin{table}[t]
\centering
\caption{SPAR-DDP solutions at $T=288$.}
\label{tab:solution_checks}
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}lrrrrrrr@{}}
\toprule
 & Power & Energy & PV & $V_{\min}$ & Lowest & Error & Excess\\
System & [\%] & [\%] & [\%] & buses & $V$ [pu] & [$10^{-6}$ pu] & [\%]\\
\midrule
""" + rows + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")

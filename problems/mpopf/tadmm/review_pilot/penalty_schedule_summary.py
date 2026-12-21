#!/usr/bin/env python3
"""Penalty-schedule comparison, large10k T=96, 16 workers: one row per run.
usage: penalty_schedule_summary.py <run dir> [...] > summary.csv
first_both_tests: first iteration with r_rms <= eps_pri and s_rel <= eps_dual (recorded pass), whether or
not the driver could attempt a repair there (the published scheme attempts none during its 20-iteration
ramp). accepted: iteration of the accepted repair, or the iteration/time limit status.
The pass column distinguishes a completed timed run from a completed warm-up trace."""
import csv, gzip, re, sys
from pathlib import Path

EPS_PRI, EPS_DUAL = 1e-5, 1e-3
w = csv.writer(sys.stdout)
w.writerow(['run', 'host', 'pass', 'trace_rows', 'rho_first', 'rho_min', 'rho_max', 'rho_last', 'first_both_tests',
            'accepted', 'repair_attempts', 'repairs', 'optimization_s', 'gap', 'violation', 'opendss_pass',
            'max_soc_disagreement_pct', 'max_substation_difference_kw', 'cone_max_gap_pu2'])
for arg in sys.argv[1:]:
    d = Path(arg)
    log = (d / 'solve.log').read_text(errors='replace') if (d / 'solve.log').exists() else ''
    pairs = lambda line: dict(re.findall(r'(\w+)=(\S+)', line))
    host = pairs(next((l for l in log.splitlines() if l.startswith('SC_HOST')), '')).get('host', '')
    done = pairs(next((l for l in log.splitlines() if l.startswith('SC_LEAN_DONE phase=timed')), ''))
    repairs = ' | '.join(l.split(' ', 1)[1] for l in log.splitlines() if l.startswith('SC_REPAIR_ATTEMPT'))  # both passes
    # A run stopped by the job limit before its timed pass is reported from its warm-up pass, which
    # computes the same iterates (column 'pass').
    tr = d / 'lean_trace_timed.csv'
    phase = 'timed'
    if not tr.exists() or not done:
        tr, phase = d / 'lean_trace_warmup.csv', 'warmup'
        done = pairs(next((l for l in log.splitlines() if l.startswith('SC_LEAN_DONE phase=warmup')), ''))
    rows = list(csv.DictReader(tr.open())) if tr.exists() else []
    rho = [float(r['rho']) for r in rows]
    both = next((r['iteration'] for r in rows if float(r['r_rms']) <= EPS_PRI and float(r['s_relative']) <= EPS_DUAL), 'none')
    conv = done.get('converged', '')
    accepted = conv if conv not in ('', '0') else ('iteration limit' if done else 'time limit')
    dss = soc = sub = ''
    s = d / 'converged_sequential' / 'summary.toml'
    if s.exists():
        rep = {k: v.strip('"') for k, v in (l.split(' = ', 1) for l in s.read_text().splitlines() if ' = ' in l)}
        dss, sub = rep.get('sequential_schedule_pass', ''), rep.get('max_substation_difference_kw', '')
        battery_trace = s.parent / 'battery.csv.gz'
        if battery_trace.exists():
            with gzip.open(battery_trace, 'rt') as f:
                soc = max((abs(float(r['SOC_engine_percent']) - float(r['SOC_opf_percent'])) for r in csv.DictReader(f)), default=0.0)
    cone = ''
    if (d / 'binding.csv').exists():
        cone = next((r['cone_max_gap'] for r in csv.DictReader((d / 'binding.csv').open()) if r['dispatch'] == 'converged'), '')
    w.writerow([d.name, host, phase, len(rows), rho[0] if rho else '', min(rho, default=''), max(rho, default=''),
                rho[-1] if rho else '', both, accepted, done.get('repair_attempts', ''), repairs,
                done.get('algorithm_s', ''), done.get('gap', ''), done.get('violation', ''), dss, soc, sub, cone])

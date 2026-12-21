#!/usr/bin/env python3
"""Per-worker peak memory for the Table IX runs: one row per run.
Worker peak = max over worker processes of VmHWM (lifetime peak resident set), read at every sample;
the last sample before the workers exit therefore holds the peak, so no short spike is missed.
Also: coordinator peak (VmHWM of the root process), worker count, and the timed run's iterations and
gap, to check the run reproduces the published one."""
import csv, re, sys
from pathlib import Path

cases = {}
for line in Path('submissions.tsv').read_text().splitlines():
    job, tag, system, T, w = line.split('\t')
    cases[job] = (tag, system, T, w)
w = csv.writer(sys.stdout)
w.writerow(['formulation', 'system', 'T', 'workers', 'job', 'max_worker_hwm_gb', 'max_worker_pss_gb',
            'coordinator_hwm_gb', 'processes', 'iterations', 'repair_attempts', 'gap', 'state'])
for job, (tag, system, T, nw) in cases.items():
    d = next(Path('results').glob(f'{system}_T{T}_wmem_{tag}_*_{job}'), None)
    row = [tag, system, T, nw, job]
    if d is None or not (d / 'memory_samples.csv').exists():
        w.writerow(row + [''] * 7 + ['no result']); continue
    rows = list(csv.DictReader((d / 'memory_samples.csv').open()))
    gb = lambda k: max(int(r[k]) for r in rows) / 2 ** 20
    log = (d / 'solve.log').read_text(errors='replace')
    done = dict(re.findall(r'(\w+)=(\S+)', next((l for l in log.splitlines() if l.startswith('SC_LEAN_DONE phase=timed')), '')))
    w.writerow(row + ['%.2f' % gb('max_child_hwm_kb'), '%.2f' % gb('max_child_pss_kb'), '%.2f' % gb('root_hwm_kb'),
                      max(int(r['processes']) for r in rows), done.get('iterations', ''), done.get('repair_attempts', ''),
                      done.get('gap', ''), 'done' if done else 'incomplete'])

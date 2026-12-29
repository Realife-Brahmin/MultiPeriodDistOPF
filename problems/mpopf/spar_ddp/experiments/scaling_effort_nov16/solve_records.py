"""Per-iteration records of one solve's log: DDP (run_paired.sh) and Ipopt (centralized_ipopt_matched.jl).
Used by campaign_score.py, which states the timing rules, and kamiak/collect_lossy_campaign.py."""
import gzip, re
from pathlib import Path

kv = lambda s: dict(re.findall(r"(\w+)=([^\s|]+)", s))


def read(p):
    p = Path(p)
    if not p.exists() and Path(str(p) + ".gz").exists():
        p = Path(str(p) + ".gz")
    return gzip.open(p, "rt", errors="ignore").read() if p.suffix == ".gz" else p.read_text(errors="ignore")


def ddp_records(text):
    if "WARMUP" in text:                                  # the timed solve only
        text = text[text.index("\nWARMUP"):]
    lines = text.splitlines()
    orig = [kv(x) for x in lines if x.startswith("FILTERDDP_ORIGINAL_PRIMAL ")]
    timing = [kv(x) for x in lines if x.startswith("FILTERDDP_ITER_TIMING ")]
    table = {}
    for x in lines:
        m = re.match(r"^\s*(\d+)\s+([-0-9.]+e[-+]\d+)\s+([0-9.]+e[-+]\d+)\s", x)
        if m: table[int(m[1])] = (float(m[2]), float(m[3]))
    solve = float(re.search(r"solve complete: ([0-9.]+) s", text)[1])
    setup = solve - sum(float(t["total_s"]) for t in timing)
    recs, elapsed = [], 0.0
    for i, t in enumerate(timing):
        k = int(t["iteration"])
        o = orig[i] if len(orig) == len(timing) else None
        if o is not None:
            assert (o["iteration"], o["barrier_iteration"]) == (t["iteration"], t["barrier_iteration"])
        obj, internal = (float(o["objective"]), float(o["primal_inf"])) if o else table.get(k, (float("nan"), float("nan")))
        recs.append(dict(iteration=k, objective=obj, internal=internal,
                         original=float(o["original_max"]) if o else float("nan"),
                         seconds=setup + elapsed + float(t["backward_s"])))
        elapsed += float(t["total_s"])
    return recs, solve


def ipopt_records(text, internal_log):
    orig = {}
    for line in read(internal_log).splitlines():
        m = re.match(r"^\s*(\d+)r?\s+([-0-9.]+e[-+]\d+)\s+([0-9.]+e[-+]\d+)\s", line)
        if m: orig[int(m[1])] = float(m[3])
    recs = []
    for line in text.splitlines():
        if line.startswith("IPOPT_ITER "):
            d = kv(line); k = int(d["iteration"])
            recs.append(dict(iteration=k, objective=float(d["objective"]), internal=float(d["inf_pr"]),
                             original=orig.get(k, float("nan")), seconds=float(d["elapsed_s"])))
    solve = float(re.search(r"solve_time_s=([0-9.]+)", text)[1])
    return recs, solve

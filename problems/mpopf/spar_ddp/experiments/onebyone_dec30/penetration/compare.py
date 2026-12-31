"""python compare.py: sf15k with batteries and PV on 5% and 2.5% of buses, one-by-one closing on auto against merges only.
Writes table.md. Medians of two runs; both DDP columns are from the same job and node. Ipopt: its fastest library in
penetration_dec29, other nodes. The lead is the lead in penetration_dec29 (DDP and Ipopt of the same jobs or days) divided by the change."""
import collections, csv, os, statistics as st
H = os.path.dirname(os.path.abspath(__file__)); D, O, A = collections.defaultdict(list), {}, collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(H, "..", "..", "scaling_effort_nov16", "kamiak", "penetration_dec29", "runs.csv"))):
    k = r["system"], int(r["T"]); A[k + (r["solver"],)].append(float(r["full_s"]))
    if r["solver"] == "ddp-mkl": O[k] = r["iterations"], float(r["objective"])
taken = {}
for r in csv.DictReader(open(os.path.join(H, "runs.csv"))):
    k = r["system"], int(r["T"]); D[k + (r["arm"],)].append(float(r["solve_s"]))
    assert r["replay"] == "pass" and r["iterations"] == O[k][0] and abs(float(r["objective"]) / O[k][1] - 1) < 1e-12, r
    if r["taken"]: taken.setdefault(k, set()).add(r["taken"])
L = ["| batteries on | T | merges only (s) | auto (s) | change | taken | lead over Ipopt, merges only | lead, auto |", "|---|---|---|---|---|---|---|---|"]
for s, n in (("smartds_p34u_xf_common_der5_1ph", "5%"), ("smartds_p34u_xf_common_der2p5_1ph", "2.5%")):
    for T in (24, 96, 144, 288):
        o, a = (st.median(D[s, T, x]) for x in ("ddp-mkl", "ddp-auto-b5-mkl"))
        p, i = (min(st.median(A[s, T, x]) for x in v) for v in (("ddp", "ddp-mkl"), ("ma57", "ma57-mkl", "ma97", "ma97-mkl")))
        L.append(f"| {n} | {T} | {o:.2f} | {a:.2f} | {a/o-1:+.0%} | {' / '.join(sorted(taken[s, T]))} | {i/p:.2f} | {i/p*o/a:.2f} |")
open(os.path.join(H, "table.md"), "w", newline="\n").write("\n".join(L) + "\n"); print("\n".join(L))

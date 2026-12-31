"""python compare_solvers.py: DDP, Ipopt, Gurobi and MOSEK on the campaign's 24 cases. Writes solvers_table.md.
Medians of two repeats (more where a case ran twice). DDP: the version with one-by-one closing (onebyone_dec30/repeats.csv). Ipopt: its fastest library
(lossy_campaign_dec28). Gurobi: the faster setting that ends as OPTIMAL."""
import collections, csv, os, statistics as st
H = os.path.dirname(os.path.abspath(__file__)); K = os.path.join(H, "..", "scaling_effort_nov16", "kamiak")
N = {"ieee123C_1ph": "ieee123", "ieee2522C_1ph": "med2522", "ieee9500xf_common_1ph": "med4k",
     "smartds_p1u_xf_common_1ph": "sf7k", "large10kC_1ph": "large10k", "smartds_p34u_xf_common_1ph": "sf15k"}
rows = lambda *p: list(csv.DictReader(open(os.path.join(*p))))
passed = lambda r: r["replay"] == "pass" and r["below_limit"] == r["above_limit"] == "0"
I = collections.defaultdict(list)
for r in rows(K, "lossy_campaign_dec28", "runs.csv"):
    if r["solver"].startswith("ma"):
        assert passed(r) and r["status"] == "LOCALLY_SOLVED", r
        I[r["system"], int(r["T"]), r["solver"]].append((float(r["full_s"]), float(r["objective"])))
D = collections.defaultdict(list)
for r in rows(H, "..", "onebyone_dec30", "repeats.csv"): assert passed(r); D[r["system"], int(r["T"])].append((float(r["solve_s"]), float(r["objective"])))
C = collections.defaultdict(list)
for r in rows(H, "full", "runs.csv"):
    if r["status"] == "OPTIMAL": assert passed(r), r; C[r["system"], int(r["T"]), r["solver"], r["setting"]].append((float(r["solve_s"]), float(r["objective"])))
L = ["| system | T | DDP | Ipopt | Gurobi 13 | Gurobi 14 | MOSEK | DDP's lead over Ipopt | over the best of all | best other | objectives within |",
     "|---|---|---|---|---|---|---|---|---|---|---|"]
for s, n in N.items():
    for T in (24, 96, 144, 288):
        def best(X, *k):                                             # (median time, objective) of the fastest arm
            v = [x for q, x in X.items() if q[:2 + len(k)] == (s, T) + k]; assert v and all(len(x) >= 2 for x in v), (s, T, k)
            return min((st.median(t for t, _ in x), x[0][1]) for x in v)
        d, o = best(D), {"Ipopt": best(I), "Gurobi 13": best(C, "gurobi13"), "Gurobi 14": best(C, "gurobi14"), "MOSEK": best(C, "mosek")}
        w = min(o, key=lambda k: o[k][0]); J = [d[1]] + [x[1] for x in o.values()]
        L.append(f"| {n} | {T} | {d[0]:.2f} | " + " | ".join(f"{x[0]:.2f}" for x in o.values()) +
                 f" | {o['Ipopt'][0]/d[0]:.2f} | {o[w][0]/d[0]:.2f} | {w} | {100*(max(J)/min(J)-1):.5f}% |")
open(os.path.join(H, "solvers_table.md"), "w", newline="\n").write("\n".join(L) + "\n"); print("\n".join(L))

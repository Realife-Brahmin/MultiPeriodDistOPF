"""python compare.py: repeats.csv against the DDP and Ipopt times behind the paper's Table IV (December 30, 2026).
Medians, each side with its faster library; sf7k and sf15k at T=288 from stop_dec29, as in the paper. Writes repeats_table.md."""
import collections, csv, os, statistics as st
H = os.path.dirname(os.path.abspath(__file__)); K = os.path.join(H, "..", "scaling_effort_nov16", "kamiak")
N = {"ieee123C_1ph": "ieee123", "ieee2522C_1ph": "med2522", "ieee9500xf_common_1ph": "med4k",
     "smartds_p1u_xf_common_1ph": "sf7k", "large10kC_1ph": "large10k", "smartds_p34u_xf_common_1ph": "sf15k"}
def read(path, t):
    D = collections.defaultdict(list); O = {}
    for r in csv.DictReader(open(path)):
        assert r["status"] in ("0", "LOCALLY_SOLVED") and r["replay"] == "pass" and r["below_limit"] == r["above_limit"] == "0", r
        k = r["system"], int(r["T"]), r.get("solver") or "new"; D[k].append(float(r[t])); O[k] = r["iterations"], float(r["objective"]), r.get("taken")
    return D, O
A, OA = read(os.path.join(K, "lossy_campaign_dec28", "runs.csv"), "full_s")
for x, y in zip((A, OA), read(os.path.join(K, "stop_dec29", "runs.csv"), "full_s")): x.update(y)
B, OB = read(os.path.join(H, "repeats.csv"), "solve_s")
best = lambda s, T, arms: min(st.median(A[s, T, a]) for a in arms if (s, T, a) in A)
L = ["| system | T | DDP, paper (s) | DDP, new (s) | change | Ipopt (s) | lead, paper | lead, new | closing taken |", "|---|---|---|---|---|---|---|---|---|"]
for s, n in N.items():
    for T in (24, 96, 144, 288):
        o, i, b = best(s, T, ("ddp", "ddp-mkl")), best(s, T, ("ma57", "ma57-mkl", "ma97", "ma97-mkl")), st.median(B[s, T, "new"])
        x, y = OB[s, T, "new"], OA[s, T, "ddp-mkl"]
        assert len(B[s, T, "new"]) == 2 and x[0] == y[0] and abs(x[1] / y[1] - 1) < 1e-12, (s, T, x, y)
        L.append(f"| {n} | {T} | {o:.2f} | {b:.2f} | {b/o-1:+.0%} | {i:.2f} | {i/o:.2f} | {i/b:.2f} | {x[2]} |")
open(os.path.join(H, "repeats_table.md"), "w", newline="\n").write("\n".join(L) + "\n"); print("\n".join(L))

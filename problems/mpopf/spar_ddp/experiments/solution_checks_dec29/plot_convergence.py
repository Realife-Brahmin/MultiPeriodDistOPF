"""How a DDP solve converges, read from its log: step length above, errors and barrier parameter below.

    python plot_convergence.py out.png "title=log" ["title=log" ...]      (plain or .gz logs)

Logs need FILTERDDP_TIMING_DIAGNOSTIC=1, which run_paired.sh always sets."""
import gzip, re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PR, DU, CS, MU, INK, SOFT = "#2C6FBB", "#C77700", "#6A3D9A", "#6B6B6B", "#222222", "#6B6B6B"


def read(path):
    t = (gzip.open if path.endswith("gz") else open)(path, "rt", errors="replace").read()
    t = t[t.rindex("entering solve!"):]                     # after the warm-up
    rows = {int(m[0]): [float(x) for x in m[1:]] for m in
            re.findall(r"^ +(\d+) +([-\d.]+e[+-]\d+) +([\d.]+e[+-]\d+) +([\d.]+e[+-]\d+) +([\d.]+e[+-]\d+) ", t, re.M)}
    steps, mu = {}, {}
    for k, out, a, m in re.findall(r"ITER_TIMING iteration=(\d+) .*?outcome=(\w+) step_size=([\d.e+-]+) .*?mu=([\d.e+-]+)", t):
        mu.setdefault(int(k), float(m))
        if out == "accepted":
            steps[int(k)] = float(a)
    secs = float(re.search(r"solve complete: ([\d.]+) s", t).group(1))
    return rows, steps, mu, secs


cases = [a.split("=", 1) for a in sys.argv[2:]]
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 10, "text.color": INK, "axes.edgecolor": "#BBBBBB",
                     "axes.labelcolor": INK, "xtick.color": SOFT, "ytick.color": SOFT})
data = [read(p) for _, p in cases]
last = max(max(r) for r, *_ in data)
fig, ax = plt.subplots(2, len(cases), figsize=(3.9 * len(cases) + 0.6, 6.2), sharex=True, sharey="row", squeeze=False)
for c, ((name, _), (rows, steps, mu, secs)) in enumerate(zip(cases, data)):
    a, b = ax[0][c], ax[1][c]
    k = sorted(steps)
    a.bar(k, [steps[i] for i in k], width=0.72, color=PR, linewidth=0)
    short = sum(steps[i] < 0.1 for i in k)
    a.set_title(f"{name}\n{max(rows)} iterations, {short} of them below a tenth of a step", fontsize=10.5, loc="left", color=INK)
    x = sorted(rows)
    for col, colr, lab in ((1, PR, "primal error"), (2, DU, "dual error"), (3, CS, "complementarity error")):
        b.semilogy(x, [max(rows[i][col], 1e-11) for i in x], color=colr, lw=2, label=lab, solid_capstyle="round")
    m = sorted(mu)
    b.step(m, [mu[i] for i in m], where="post", color=MU, lw=1.5, ls=(0, (4, 2)), label="barrier parameter")
    b.axhline(1e-6, color="#999999", lw=1)
    b.set_xlabel("Iteration")
    if c == 0:
        b.text(last, 1.5e-6, "tolerance", ha="right", va="bottom", fontsize=9, color=SOFT)
for a in ax.flat:
    a.grid(axis="y", color="#E8E8E8", lw=0.8); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)
ax[0][0].set_ylabel("Step length (1 = full step)"); ax[0][0].set_ylim(0, 1.05); ax[0][0].set_xlim(-1, last + 1)
ax[1][0].set_ylabel("Error (log scale)")
fig.legend(*ax[1][0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False, fontsize=10)
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig(sys.argv[1], dpi=130, facecolor="white")
for (n, _), (rows, steps, mu, secs) in zip(cases, data):
    first = sum(1 for i in steps if mu[i] == mu[0])
    print(n, "| iterations", max(rows), "| in the first barrier stage", first, "| steps < 0.1:", sum(v < .1 for v in steps.values()), "|", secs, "s")

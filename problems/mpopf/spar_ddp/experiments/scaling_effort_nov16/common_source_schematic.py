"""Schematics of the common-source decks of med3980, sf6937 and P34U for the SPAR-DDP paper: the
feeders with every tie open, amber PV squares, lavender battery rings, and concentric rings where a
substation transformer feeds the network. All transformers start from one 1.05 pu supply bus, so
the branches to that bus are not drawn. Topology and devices come from the decks, bus positions
from the source models' coordinate files; reading and placing are the MSOPF generator's
(problems/msopf/root_level/network_schematic.py, unchanged).

Two departures from the map. P34U's rural lines (SHORTEN) are drawn shortened: they run 20 km into the
hills north-east of Morgan Hill with 1% of the buses and took half the picture. And where a line ends
next to a line it is not connected to (an open tie of the source model), its end is drawn GAP units
short, so that two feeders do not look like a loop. The networks themselves are trees.

    python common_source_schematic.py <med3980|sf6937|p34u> <out.svg> [folder with the raw SMART-DS files]
    inkscape <out.svg> --export-area-drawing --export-type=pdf --export-filename=<out.pdf>
"""
import math, re, sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(REPO / "problems" / "msopf" / "root_level"))
import network_schematic as ns

DECK = {"med3980": "ieee9500xf", "sf6937": "smartds_p1u_xf", "p34u": "smartds_p34u_xf"}
LINE, SUB = "#8E8696", "#51435F"                                     # the paper's slate, lighter for the lines
PV, PV_EDGE, BAT, BAT_EDGE = "#C99746", "#8C612F", "#EEE7F6", "#7956A6"
WIDTH = 3000                                                         # drawing units across
GAP = 35                                                             # drawing units left open at an open tie
# feeders of one substation, shortened towards it: name in the bus, radius kept, scale beyond it
SHORTEN = {"p34u": ("p34uhs6_1247", 150, 0.3)}

def coordinates(system, raw):
    if system == "med3980":
        return ns.coords(system)[0]
    xy = {}
    for f in raw.rglob("*"):
        if f.name.lower() == "buscoords.dss":
            for l in f.read_text().splitlines():
                p = l.split()
                if len(p) == 3: xy[p[0].lower()] = (float(p[1]), float(p[2]))
    lat = sum(v[1] for v in xy.values()) / len(xy)
    return {k: (v[1], -v[0] * math.cos(math.radians(lat))) for k, v in xy.items()}      # north to the right

def shorten(at, adj, feeds, name, keep, scale):
    """Buses fed from the substation `name`, moved towards it; returns how many were moved."""
    roots = [b for b in feeds if name in b]
    x0, y0 = at[roots[0]]
    seen, todo, moved = set(roots), list(roots), 0
    while todo:
        b = todo.pop(); d = math.dist(at[b], (x0, y0))
        if d > keep:
            s = (keep + scale * (d - keep)) / d; moved += 1
            at[b] = (x0 + s * (at[b][0] - x0), y0 + s * (at[b][1] - y0))
        for c in adj[b]:
            if c not in seen: seen.add(c); todo.append(c)
    return moved

def open_ends(at, adj, fixed):
    """Line ends drawn on top of a line they are not connected to, pulled back by GAP."""
    cell = defaultdict(list)
    for b, (x, y) in at.items(): cell[int(x // 8), int(y // 8)].append(b)
    ends = []
    for b in at:
        if len(adj[b]) != 1 or b in fixed: continue
        x, y = at[b]
        close = {c for i in (-1, 0, 1) for j in (-1, 0, 1) for c in cell[int(x // 8) + i, int(y // 8) + j] if math.dist(at[c], at[b]) < 8}
        seen, todo = {b: 0.0}, [b]                                   # what is near along the lines is no open tie
        while todo:
            u = todo.pop()
            for v in adj[u]:
                d = seen[u] + math.dist(at[u], at[v])
                if v not in seen and d < 5 * GAP: seen[v] = d; todo.append(v)
        if close - set(seen): ends.append(b)
    cut = {}
    for b in ends:                                                   # walk in from the end, to a branch or device at most
        left, prev, here = GAP, None, b
        while left > 0:
            nxt = [v for v in adj[here] if v != prev][0]
            d = math.dist(at[here], at[nxt])
            if d > left:
                s = min(left, 0.6 * d) / d
                cut[here] = (at[here][0] + s * (at[nxt][0] - at[here][0]), at[here][1] + s * (at[nxt][1] - at[here][1])); break
            left -= d; cut[here] = None                              # segment dropped
            if len(adj[nxt]) != 2 or nxt in fixed: break
            prev, here = here, nxt
    return cut

def main(system, out, raw):
    src = DECK[system] + "_1ph"
    master = (REPO / "test_networks" / (DECK[system] + "_common_1ph") / "Master.dss").read_text()
    supply = ns.bus(re.search(r"(?i)new circuit\.\S+.*?bus1=(\S+)", master)[1])
    moved = {n.lower(): int(k) for n, k in re.findall(r"(?im)^line\.(\S+)\.bus([12])=\S+", master)}
    lines, pvs, bats, _ = ns.deck(dict(deck=src, variant=None, closed=[], subs=[], added={}))
    lines = [l for l in lines if not l[3]]                            # no ties
    feeds = [b if moved[n] == 1 else a for n, a, b, _ in lines if n in moved]            # the transformer's other end
    feeds += [b if a == supply else a for n, a, b, _ in lines if n not in moved and supply in (a, b)]
    lines = [l for l in lines if l[0] not in moved and supply not in l[1:3]]
    pos, lost = ns.place(lines, coordinates(system, raw))
    assert not lost, f"{len(lost)} buses without a position"
    xs, ys = zip(*pos.values()); k = WIDTH / (max(xs) - min(xs))
    at = {b: ((x - min(xs)) * k, (max(ys) - y) * k) for b, (x, y) in pos.items()}
    adj = defaultdict(list)
    for _, a, b, _ in lines: adj[a].append(b); adj[b].append(a)
    shortened = shorten(at, adj, feeds, *SHORTEN[system]) if system in SHORTEN else 0
    cut = open_ends(at, adj, set(pvs) | set(bats) | set(feeds))
    T = at.__getitem__
    W, H = max(x for x, _ in at.values()), max(y for _, y in at.values())
    dense = (4000 / len(lines)) ** 0.7                               # smaller marks on the larger feeders
    lw, sq, r, R = 4.2 * dense, 17 * dense, 13 * dense, 34 * max(dense, 0.7)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" width="{W + 80:.0f}" '
         f'height="{H + 80:.0f}" viewBox="-40 -40 {W + 80:.0f} {H + 80:.0f}">',
         f'<!-- {system}: {DECK[system]}_common_1ph; written by common_source_schematic.py -->',
         f'<g inkscape:groupmode="layer" inkscape:label="network" id="layer-network" stroke="{LINE}" stroke-width="{lw:.2f}" stroke-linecap="round">']
    for _, a, b, _ in lines:
        if cut.get(a, 0) is None or cut.get(b, 0) is None: continue
        (ax, ay), (bx, by) = cut.get(a, T(a)), cut.get(b, T(b))
        if abs(ax - bx) + abs(ay - by) > 1e-6: o.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{bx:.1f}" y2="{by:.1f}"/>')
    o.append(f'</g>\n<g inkscape:groupmode="layer" inkscape:label="batteries" id="layer-batteries" fill="{BAT}" stroke="{BAT_EDGE}" stroke-width="{0.24 * r:.2f}">')
    o += [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}"/>' for x, y in map(T, bats)]
    o.append(f'</g>\n<g inkscape:groupmode="layer" inkscape:label="pv" id="layer-pv" fill="{PV}" stroke="{PV_EDGE}" stroke-width="{0.1 * sq:.2f}">')
    o += [f'<rect x="{x - sq / 2:.1f}" y="{y - sq / 2:.1f}" width="{sq:.1f}" height="{sq:.1f}"/>' for x, y in map(T, pvs)]
    o.append('</g>\n<g inkscape:groupmode="layer" inkscape:label="substations" id="layer-substations">')
    marks = []
    for x, y in map(T, feeds):                                       # transformers of one substation share a mark
        if all(math.hypot(x - a, y - b) > 2 * R for a, b in marks): marks.append((x, y))
    for x, y in marks:
        o += [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{R:.1f}" fill="white" fill-opacity="0.75" stroke="{SUB}" stroke-width="{0.2 * R:.1f}"/>',
              f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{0.45 * R:.1f}" fill="none" stroke="{SUB}" stroke-width="{0.18 * R:.1f}"/>']
    Path(out).write_text("\n".join(o + ["</g>", "</svg>"]), encoding="utf-8")
    print(f"{system}: {len(lines)} branches drawn, {len(pvs)} PV, {len(bats)} batteries, {len(feeds)} transformers at {len(marks)} substations, "
          f"{shortened} buses on shortened lines, {len([1 for v in cut.values() if v])} open ends pulled back; {W:.0f} x {H:.0f}")

if __name__ == "__main__":
    system, out = sys.argv[1:3]
    raw = {"sf6937": "smartds_sfo_p1u", "p34u": "smartds_sfo_p34u"}.get(system, "")
    main(system, out, Path(sys.argv[3]) if len(sys.argv) > 3 else REPO / "test_networks" / "sources" / raw)

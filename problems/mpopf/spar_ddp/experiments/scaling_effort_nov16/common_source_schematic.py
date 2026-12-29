"""Schematics of the common-source decks of med3980, sf6937 and P34U for the SPAR-DDP paper: the
feeders with every tie open, amber PV squares, lavender battery rings, and concentric rings where a
substation transformer feeds the network. All transformers start from one 1.05 pu supply bus, so
the branches to that bus are not drawn. Topology and devices come from the decks, bus positions
from the source models' coordinate files; reading and placing are the MSOPF generator's
(problems/msopf/root_level/network_schematic.py, unchanged).

    python common_source_schematic.py <med3980|sf6937|p34u> <out.svg> [folder with the raw SMART-DS files]
    inkscape <out.svg> --export-area-drawing --export-type=pdf --export-filename=<out.pdf>
"""
import math, re, sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(REPO / "problems" / "msopf" / "root_level"))
import network_schematic as ns

DECK = {"med3980": "ieee9500xf", "sf6937": "smartds_p1u_xf", "p34u": "smartds_p34u_xf"}
LINE, SUB = "#8E8696", "#51435F"                                     # the paper's slate, lighter for the lines
PV, PV_EDGE, BAT, BAT_EDGE = "#C99746", "#8C612F", "#EEE7F6", "#7956A6"
WIDTH = 3000                                                         # drawing units across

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
    T = lambda b: ((pos[b][0] - min(xs)) * k, (max(ys) - pos[b][1]) * k)
    H = (max(ys) - min(ys)) * k
    dense = (4000 / len(lines)) ** 0.7                               # smaller marks on the larger feeders
    lw, sq, r, R = 4.2 * dense, 17 * dense, 13 * dense, 34 * max(dense, 0.7)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" width="{WIDTH + 80}" '
         f'height="{H + 80:.0f}" viewBox="-40 -40 {WIDTH + 80} {H + 80:.0f}">',
         f'<!-- {system}: {DECK[system]}_common_1ph; written by common_source_schematic.py -->',
         f'<g inkscape:groupmode="layer" inkscape:label="network" id="layer-network" stroke="{LINE}" stroke-width="{lw:.2f}" stroke-linecap="round">']
    for _, a, b, _ in lines:
        (ax, ay), (bx, by) = T(a), T(b)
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
    print(f"{system}: {len(lines)} branches drawn, {len(pvs)} PV, {len(bats)} batteries, {len(feeds)} transformers at {len(marks)} substations")

if __name__ == "__main__":
    system, out = sys.argv[1:3]
    raw = {"sf6937": "smartds_sfo_p1u", "p34u": "smartds_sfo_p34u"}.get(system, "")
    main(system, out, Path(sys.argv[3]) if len(sys.argv) > 3 else REPO / "test_networks" / "sources" / raw)

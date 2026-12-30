"""Decks of P34U (sf15k) with fewer batteries and PV units: python lower_penetration_decks.py

smartds_p34u_xf_common_1ph has a battery on 10% of its buses and a PV unit on 10%. The decks written here
keep a half (5%) and a quarter (2.5%) of them. The units kept are the full deck's, with their ratings, so the
fleets shrink with the count. Buses with both, with a battery only and with PV only are thinned alike, from
one random order per group (fixed seed), so the 2.5% units are among the 5% ones. Everything else is the full deck.
"""
import random, re
from pathlib import Path

DECKS = Path(__file__).resolve().parents[5] / "test_networks"
SOURCE, FULL = DECKS / "smartds_p34u_xf_1ph", DECKS / "smartds_p34u_xf_common_1ph"
LEVELS = {"smartds_p34u_xf_common_der5_1ph": (0.5, "5%"), "smartds_p34u_xf_common_der2p5_1ph": (0.25, "2.5%")}

def units(name):
    lines = [l for l in (SOURCE / name).read_text().splitlines() if l.lower().startswith("new ")]
    return {re.search(r"(?i)\bbus1=(\S+?)\.1\b", l)[1]: l for l in lines}

pv, bat = units("PVSystem.dss"), units("Storage.dss")
load = sum(float(x) for x in re.findall(r"(?im)^new load\..*?\bkW=([\d.]+)", (SOURCE / "Loads.dss").read_text()))
groups = [sorted(set(pv) & set(bat)), sorted(set(bat) - set(pv)), sorted(set(pv) - set(bat))]
rng = random.Random(2034)
for g in groups: rng.shuffle(g)
for deck, (share, label) in LEVELS.items():
    keep = {b for g in groups for b in g[:round(share * len(g))]}
    out = DECKS / deck; out.mkdir(exist_ok=True)
    for name, fleet, what, rating in (("PVSystem.dss", pv, "PV units", "Pmpp"), ("Storage.dss", bat, "batteries", "kWrated")):
        kept = [l for b, l in fleet.items() if b in keep]
        kw = sum(float(re.search(rf"\b{rating}=([\d.]+)", l)[1]) for l in kept)
        head = (f"! {deck}: {len(kept)} of the {len(fleet)} {what} of smartds_p34u_xf_1ph ({label} of the buses), ratings unchanged;\n"
                f"! together {100 * kw / load:.1f} % of the total load. Written by experiments/scaling_effort_nov16/lower_penetration_decks.py.\n")
        (out / name).write_text(head + "\n".join(kept) + "\n", newline="\n")
        print(deck, len(kept), what, f"{100 * kw / load:.1f}% of load")
    print("   buses with both:", len(keep & set(pv) & set(bat)))
    master = (FULL / "Master.dss").read_text().replace("smartds_p34u_xf_common_1ph", deck)
    for a, b in (("Redirect Capacitor.dss", "Redirect ../smartds_p34u_xf_common_1ph/Capacitor.dss"),
                 ("Redirect ../smartds_p34u_xf_1ph/PVSystem.dss", "Redirect PVSystem.dss"),
                 ("Redirect ../smartds_p34u_xf_1ph/Storage.dss", "Redirect Storage.dss"),
                 ("loads (the dataset's own peak hour), PV and batteries are the source deck's;",
                  f"loads (the dataset's own peak hour) are the source deck's, and so are the PV units and batteries,\n!     of which this deck keeps those on {label} of the buses each (lower_penetration_decks.py);")):
        assert master.count(a) == 1, a
        master = master.replace(a, b)
    (out / "Master.dss").write_text(master, newline="\n")

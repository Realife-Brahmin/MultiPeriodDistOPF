# lowest/highest voltage of a deck with PV and batteries off, at several load levels
using OpenDSSDirect, Printf
const ODD = OpenDSSDirect
for deck in ARGS[2:end], sc in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5)
    ODD.Text.Command("clear"); ODD.Text.Command("redirect [$(joinpath(ARGS[1], deck, "Master.dss"))]")
    ODD.Text.Command("BatchEdit PVSystem..* enabled=false"); ODD.Text.Command("BatchEdit Storage..* enabled=false")
    ODD.Text.Command("Set LoadMult=$sc"); ODD.Text.Command("Set mode=snapshot"); ODD.Text.Command("Set maxiterations=100"); ODD.Text.Command("Solve")
    v = ODD.Circuit.AllBusMagPu()
    @printf("%-26s load x%.1f converged=%s buses=%d lowest=%.4f highest=%.4f below 0.95: %d  import=%.0f kW\n", deck, sc, ODD.Solution.Converged(), length(v), minimum(v), maximum(v), count(<(0.95), v), -real(first(ODD.Circuit.TotalPower())))
end

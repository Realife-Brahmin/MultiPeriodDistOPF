import re,glob,sys
S=sys.argv[1]
for a in "013":
    f=glob.glob(f"{S}/steps/arm{a}/fddp*.log")[0]
    P=[];G=[]
    seen=False
    for l in open(f,encoding="utf-8",errors="replace"):
        if l.startswith("entering solve!"): P=[];G=[]
        if l.startswith("FILTERDDP_PROCS_PASS"): P.append(dict(re.findall(r"(\w+)=([-0-9.e+]+)",l)))
        if l.startswith("FILTERDDP_PROCS_TRIAL"): G.append(dict(re.findall(r"(\w+)=([-0-9.e+]+)",l)))
    g={x["iteration"]:x for x in G}
    print(f"option {a}: passes={len(P)} pass time {sum(float(p['total_s']) for p in P):.1f}s mean {sum(float(p['total_s']) for p in P)/len(P):.2f}")
    for p in P[:6]:
        t=g.get(p["iteration"],{})
        print("  it %s mu=%s barrier_err=%s dual=%s primal=%s | step=%s gamma_z=%s"%(p["iteration"],p["mu"],p.get("barrier_err"),p["dual_inf"],p["primal_inf"],t.get("gamma"),t.get("gamma_z")))

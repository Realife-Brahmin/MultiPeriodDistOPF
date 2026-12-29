# iterations and time to 0.1% of the run's own final objective with original primal <= 1e-5
import re,sys,glob,os
for f in sorted(glob.glob(sys.argv[1])):
    obj={};pr={};t={};cum=0;fin=None
    for l in open(f,errors="replace"):
        if l.startswith("entering solve!"): obj={};pr={};t={};cum=0
        m=re.match(r"^ +(\d+) +([-0-9.]+e\S+) +(\S+) +(\S+) +(\S+)",l)
        if m: obj[int(m[1])]=float(m[2])
        m=re.match(r"FILTERDDP_ORIGINAL_PRIMAL iteration=(\d+) .*original_max=(\S+)",l)
        if m: pr[int(m[1])]=float(m[2])
        m=re.match(r"FILTERDDP_ITER_TIMING iteration=(\d+) .*backward_s=(\S+) .*total_s=(\S+)",l)
        if m: t.setdefault(int(m[1]),cum+float(m[2])); cum+=float(m[3])
        m=re.search(r"FilterDDP objective=(\S+)",l)
        if m: fin=float(m[1])
    if fin is None: print(f,"no result"); continue
    k=[i for i in sorted(obj) if abs(obj[i]-fin)<=1e-3*abs(fin) and pr.get(i,9)<=1e-5]
    print(os.path.basename(f)[5:60], "near-optimal at", k[0] if k else None, round(t.get(k[0],-1),1) if k else "", "s | full", max(obj), round(cum,1),"s", "" if pr else "(no primal lines)")

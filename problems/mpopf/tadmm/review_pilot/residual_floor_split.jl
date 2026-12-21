# Where the tADMM primal residual x - z sits at a saved repair snapshot: batteries at a power
# limit, at a state-of-charge limit, or interior. Shows whether the residual floor comes from
# interior-point offsets at active bounds or from noise everywhere.
# usage: julia --project=<review_pilot> residual_floor_split.jl instance.jls snapshot.jls
using Serialization, Printf, Statistics
d=deserialize(ARGS[1]); s=deserialize(ARGS[2]); bs=d[:Bset]; T=d[:T]; dt=d[:delta_t_h]; base=d[:kVA_B]
x=s[:x]; z=s[:z]; r=x.-z; nb=length(bs)
pmax=[d[:P_B_R_pu][j] for j in bs]
# state of charge implied by z (as the battery step models it, net power only)
eta=parse(Float64,get(ENV,"SC_ETA","1.0"))
B=similar(z); for n in 1:nb
    b=d[:B0_pu][bs[n]]
    for t in 1:T; p=z[n,t]; b-= dt*(p>=0 ? p/eta : p*eta); B[n,t]=b; end
end
bmin=[d[:soc_min][j]*d[:B_R_pu][j] for j in bs]; bmax=[d[:soc_max][j]*d[:B_R_pu][j] for j in bs]
cls=fill(:interior,nb,T)
for n in 1:nb, t in 1:T
    abs(abs(z[n,t])-pmax[n])<=1e-4*pmax[n] && (cls[n,t]=:power_limit; continue)
    (B[n,t]-bmin[n]<=1e-4*bmax[n] || bmax[n]-B[n,t]<=1e-4*bmax[n]) && (cls[n,t]=:soc_limit)
end
@printf("SNAPSHOT k=%d rho=%.1f r_rms=%.3e r_max=%.3e pu (%.3f kW)\n",s[:k],s[:rho],sqrt(mean(abs2,r)),maximum(abs,r),maximum(abs,r)*base)
tot=sum(abs2,r)
for c in (:power_limit,:soc_limit,:interior)
    m=cls.==c; n=count(m); n==0 && continue
    rc=r[m]
    @printf("CLASS %-12s entries=%6d (%.1f%%) share_of_r2=%.3f rms=%.3e max=%.3e pu  median|r|=%.3e\n",
        c,n,100n/length(r),sum(abs2,rc)/tot,sqrt(mean(abs2,rc)),maximum(abs,rc),median(abs.(rc)))
end
# distance of z and x from the power limit where z is at it (interior-point offset)
m=cls.==:power_limit
if any(m)
    dz=[pmax[n]-abs(z[n,t]) for n in 1:nb, t in 1:T][m]; dx=[pmax[n]-abs(x[n,t]) for n in 1:nb, t in 1:T][m]
    @printf("AT_POWER_LIMIT offset z: median %.3e max %.3e | offset x: median %.3e max %.3e pu\n",median(dz),maximum(dz),median(dx),maximum(dx))
end
# residual by period
rt=vec(sqrt.(mean(abs2,r;dims=1)))
@printf("PERIODS worst five: %s\n",join([@sprintf("t=%d %.2e",t,rt[t]) for t in partialsortperm(rt,1:5;rev=true)],", "))

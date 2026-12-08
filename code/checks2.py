from nf import *
from nyq import nyq
import numpy as np
# (1) parity: random symbols with a(-1) outside (phs,phu): winding about phs or phu never both zero
rng=np.random.default_rng(1); bad=0; cnt=0
for _ in range(3000):
    lead=rng.normal(size=3); lag=rng.normal(size=3)
    a=lambda t: sum(lead[k]*t**(-(k+1)) for k in range(3))+sum(lag[k]*t**k for k in range(3))
    s=a(1+0j).real
    if abs(s)<0.2: continue
    af=lambda t: a(t)/s; am=af(-1+0j).real
    if phs<am<phu: continue
    ws,ds=winding(af,phs,K=2**13); wu,du=winding(af,phu,K=2**13)
    if min(ds,du)<1e-3: continue
    cnt+=1; bad += (ws==0 and wu==0)
print('parity check: symbols with a(-1) outside band',cnt,'determinate among them',bad)
# (2) norm-convergent mixture is indeterminate: a=(1-l)/t + l*A
for l in [0.5,0.2,0.05]:
    for th in [0.3,0.9]:
        af=lambda t: (1-l)/t + l*th/(1-(1-th)*t)
        print('mixture lam',l,'adaptive gain',th,'wind',winding(af,phs)[0],winding(af,phu)[0])
# (3) Nyquist family, non-AR paths vs limit formula
def limit_formula(i):
    k=np.arange(len(i)); s=np.sum(((-1.0)**k)*i) + np.sum(i*phu**(-k-1.0))
    return sigma*kappa*s/(beta*(phu-phs))
for name,path in [('blip at t=1',lambda N:(np.arange(N)==1)*1.0),('delayed permanent from t=1',lambda N:(np.arange(N)>=1)*1.0*0.999**np.arange(N)),('AR 0.6',lambda N:0.6**np.arange(N))]:
    res=[]
    for lam in [0.03,0.01,0.005]:
        a=nyq(lam); N=int(min(4000,40/lam+400)); ks,e=coeffs(a,kmin=-N,kmax=2); E=build_E(ks,e,N)
        res.append(round(solve(E,path(N))[1][0],4))
    print(name,'lam .03,.01,.005 ->',res,' limit formula',round(limit_formula(path(20000)),4))

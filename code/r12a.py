# Lemma L: a zero needs gap*Rmin <= K. Compute the localization ratio Lam = K/(gap*Rmin) on a fine grid.
import numpy as np
from mpmath import mp, mpf, log
from nf import phs,phu
mp.dps=50
def quant(th,w):
    A=1-w; q=1-th; D=A-phs; G=1/(phu-A-w)
    n=np.arange(int(60/th)+50); al=(1-q**(n+1))*A
    Ns=int(np.sum(al<phs))
    if Ns<1: return None
    a0=th*A; g0=th*w
    Rmin=(phu-phs-(phs-a0)*g0*G)/((phs-a0)*(phu-a0))
    lK=sum(np.log((1-q**(m+1))*w)-np.log(phs-(1-q**(m+1))*A) for m in range(Ns))
    gap=(1-q**(Ns+1))*A-phs; low=phs-(1-q**Ns)*A
    return Ns,gap,low,lK,Rmin
rows=[]
for w in np.linspace(0.005,0.1335,200):
    for th in np.linspace(0.01,0.99,2000):
        r=quant(th,w)
        if r is None: continue
        Ns,gap,low,lK,Rmin=r
        if gap<=0: continue
        lam=lK-np.log(gap*Rmin)   # log(K/(gap Rmin)); zero possible only if lam>=0
        rows.append((th,w,Ns,gap,low,lam))
R=np.array(rows)
pos=R[:,5]>=0
print("cases",len(R),"zero possible (Lam>=1):",pos.sum(), f"({100*pos.mean():.2f}%)")
for k in [1,2,3,5,8,12,20,50,100]:
    s=R[(R[:,2]>=k)&(R[:,2]<max(k+1,k*1.4))]
    if len(s): 
        p=s[s[:,5]>=0]
        print(f"N*~{k}: n={len(s)} possible={len(p)}  max gap where possible={p[:,3].max() if len(p) else 0:.2e}  max lowgap where possible={p[:,4].max() if len(p) else 0:.2e} min lowgap where possible={p[:,4].min() if len(p) else 0:.2e}")
np.save('r12a.npy',R)

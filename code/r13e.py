import numpy as np, collections
from r13d import *
def lower_excl(th,w):
    A=1-w; q=1-th; D=A-phs; G=1/(phu-A-w)
    n=np.arange(int(60/th)+50); al=(1-q**(n+1))*A; ga=(1-q**(n+1))*w
    Ns=int(np.sum(al<phs))
    if Ns<2: return False
    a0=th*A; g0=th*w
    Rmin=(phu-phs-(phs-a0)*g0*G)/((phs-a0)*(phu-a0))   # R^- >= Rmin (F1 holds for any truncation level >=1)
    lKm=np.sum(np.log(ga[:Ns-1])-np.log(phs-al[:Ns-1]))
    low=phs-al[Ns-1]; gapN=al[Ns]-phs
    neg=max(0.,ga[Ns-1]/gapN-1)
    if neg==0: return True
    return np.log(Rmin*low)>lKm+np.log(neg)
ws=np.linspace(1e-3,0.1334,200); ths=np.linspace(0.0025,0.6,2000)
tot=collections.Counter(); unc=collections.Counter(); worst={}
for th in ths:
    for w in ws:
        r=quant(th,w)
        if r is None: continue
        Ns,gap,low,Lam,exc,Delta=r; b=min(Ns,30); tot[b]+=1
        if Lam>0 or exc or lower_excl(th,w): continue
        unc[b]+=1
        if b not in worst or th<worst[b][0]: worst[b]=(round(th,4),round(w,4),gap,low)
print('N* total uncovered smallest-theta-uncovered')
for b in sorted(tot): print(b,tot[b],unc[b],worst.get(b))

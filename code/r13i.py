# Lambda* = L/u - 1 - w(1+phs)/(1-phs) - a'(1)/Rmin  (exact a'(1)); coverage with Lemma L and lower exclusion
import numpy as np, collections
from r13d import phs,phu,L
from r13e import lower_excl
def lamstar(th,w):
    A=1-w; q=1-th; D=A-phs; G=1/(phu-A-w); u=-np.log(q)
    n=np.arange(int(60/th)+50); al=(1-q**(n+1))*A; ga=(1-q**(n+1))*w
    Ns=int(np.sum(al<phs))
    if Ns<1: return None
    a0=th*A; g0=th*w
    Rmin=(phu-phs-(phs-a0)*g0*G)/((phs-a0)*(phu-a0))
    # a'(1)=sum m a_m(1), a_m = K_m/(phs-al_m)
    lKm=0.; ap=0.
    for m in range(Ns):
        am=np.exp(lKm)/(phs-al[m]); ap+=m*am
        lKm+=np.log(ga[m])-np.log(phs-al[m])
    lK=lKm; gap=al[Ns]-phs
    Lam=L/u-1-w*(1+phs)/(1-phs)-ap/Rmin
    return Ns,Lam,np.log(gap*Rmin)>lK
ws=np.linspace(1e-3,0.1334,200); ths=np.linspace(0.0025,0.6,2000)
tot=collections.Counter(); lamok=collections.Counter(); unc=collections.Counter(); mt={}
for th in ths:
    for w in ws:
        r=lamstar(th,w)
        if r is None: continue
        Ns,Lam,exc=r; b=min(Ns,30); tot[b]+=1
        if Lam>0: lamok[b]+=1
        if Lam>0 or exc or lower_excl(th,w): continue
        unc[b]+=1; mt[b]=min(mt.get(b,9),th)
print('N* total Lambda*>0 uncovered min-theta-uncovered')
for b in sorted(tot):
    if b<=15 or unc[b]: print(b,tot[b],lamok[b],unc[b],mt.get(b))
print('overall uncovered',sum(unc.values()),'of',sum(tot.values()),' min theta',min(mt.values()) if mt else None)

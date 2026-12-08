# Lower sliver at the knife edge alpha_K = phis: compare
#  low1 = P(1)*A*D^2*theta*(1-rq)/(w*phis)   [nu' >= P - low*|S| > 0 below this]
#  low2 = K^-*(gamma_K/gap_{K+1}-1)/Rmin      [F>0 above this]
import numpy as np
from r13d import phs,phu
def edge(th,K):
    q=1-th; c=q**(K+1); w=1-phs/(1-c); A=1-w; D=A-phs
    if not (0<w<0.1335): return None
    G=1/(phu-A-w)
    # P(1)
    i=np.arange(int(80/th)+50); x=w*q**i
    lP=np.sum(np.log1p(x/A)-np.log1p(x/D))
    Ns=K+1
    n=np.arange(Ns+2); al=(1-q**(n+1))*A; ga=(1-q**(n+1))*w
    lKm=np.sum(np.log(ga[:Ns-1])-np.log(phs-al[:Ns-1]))
    a0=th*A; g0=th*w
    Rmin=(phu-phs-(phs-a0)*g0*G)/((phs-a0)*(phu-a0))
    gapN=al[Ns]-phs
    l2=lKm+np.log(max(ga[Ns-1]/gapN-1,1e-300))-np.log(Rmin)
    l1=lP+np.log(A*D*D*th*th/(w*phs))   # 1-rq ~ theta at the edge
    I=np.log(A*(D+w)/(D*(A+w)))
    return w,l1,l2,lP,lKm,I
for th in [0.005,0.01,0.02,0.03,0.05,0.08,0.1,0.12,0.15,0.2,0.3]:
    q=1-th; best=None
    for K in range(1,4000):
        r=edge(th,K)
        if r is None: continue
        w,l1,l2,lP,lKm,I=r
        ok=l1>l2
        print('th=%.3f K=%d w=%.4f  ln low1=%.1f ln low2=%.1f  %s   th*lnP=%.3f (-I=%.3f) th*lnK-=%.3f'%(th,K,w,l1,l2,'OK' if ok else 'FAIL',th*lP,-I,th*lKm))

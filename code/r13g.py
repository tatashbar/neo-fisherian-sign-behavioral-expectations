# Along every knife edge alpha_K = phis: (i) Lambda on the upper side (N*=K); (ii) low1 vs low2 on the lower side (N*=K+1)
import numpy as np
from r13d import phs,phu,L
def edge_all(th,K):
    q=1-th; c=q**(K+1); w=1-phs/(1-c); A=1-w; D=A-phs
    if not (0<w<0.1335): return None
    G=1/(phu-A-w); u=-np.log(q)
    i=np.arange(int(80/th)+50); x=w*q**i
    lP=np.sum(np.log1p(x/A)-np.log1p(x/D))
    n=np.arange(K+3); al=(1-q**(n+1))*A; ga=(1-q**(n+1))*w
    a0=th*A; g0=th*w
    Rmin=(phu-phs-(phs-a0)*g0*G)/((phs-a0)*(phu-a0))
    # upper side N*=K
    Lam=np.nan
    if K>=1:
        g=0.
        for m in range(K-1,-1,-1): g=(1+ga[m]*g)/(phs-al[m])
        Delta=g-1/(phs-al[0])
        Lam=L/u-1-w*(1+phs)/(1-phs)-(K-1)*Delta/Rmin
    # lower side N*=K+1
    Ns=K+1
    lKm=np.sum(np.log(ga[:Ns-1])-np.log(phs-al[:Ns-1])) if Ns>=2 else 0.
    gapN=al[Ns]-phs
    l2=lKm+np.log(max(ga[Ns-1]/gapN-1,1e-300))-np.log(Rmin)
    l1=lP+np.log(A*D*D*th*(th/2)/(w*phs))
    return Lam,l1-l2
res=[]
for th in np.linspace(0.002,0.6,6000):
    for K in range(0,int(8/th)+5):
        r=edge_all(th,K)
        if r is None: continue
        res.append((th,K,r[0],r[1]))
res=np.array(res)
badL=res[res[:,2]<=0]; badl=res[res[:,3]<=0]
print('edge points',len(res))
print('Lambda<=0 on upper side: count',len(badL),' min theta',badL[:,0].min() if len(badL) else None)
print('lower-sliver gap (ln low1-ln low2)<=0: count',len(badl),' min theta',badl[:,0].min() if len(badl) else None)
for lo,hi in [(0,0.05),(0.05,0.1),(0.1,0.15),(0.15,0.2),(0.2,0.3),(0.3,0.6)]:
    s=res[(res[:,0]>=lo)&(res[:,0]<hi)]
    print('theta in [%.2f,%.2f): min Lambda=%.2f  min ln(low1/low2)=%.1f'%(lo,hi,np.nanmin(s[:,2]),np.nanmin(s[:,3])))

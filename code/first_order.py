import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import *
cc=sigma*kappa/(beta*(phu-phs))
def g0(phi,rho,al,ga,a_tail,g_tail):
    g=1/(phi-a_tail-g_tail*rho)          # bounded tail solution
    for n in range(len(al)-1,-1,-1):
        g=(1+ga[n]*rho*g)/(phi-al[n])
    return g
def pi0(rho,al,ga,at,gt): return -cc*(g0(phs,rho,al,ga,at,gt)-g0(phu,rho,al,ga,at,gt))
if __name__=='__main__':
    rng=np.random.default_rng(3)
    # check against finite section
    al=rng.uniform(0,1,10); ga=rng.uniform(0,1,10)*(1-al); at,gt=0.93,0.07
    N=3000; A=np.r_[al,np.full(N-10,at)]; G=np.r_[ga,np.full(N-10,gt)]
    E=np.diag(A)+np.diag(G[:-1],1)
    for rho in [0,0.4,0.8,1]:
        i=rho**np.arange(N); i[0]=1; x,p=solve(E,i); print("check",rho,p[0],pi0(rho,al,ga,at,gt))
    rhos=np.linspace(0,1,201); cross=[]; patt={}
    for t in range(20000):
        L=rng.integers(1,15)
        s=rng.uniform(0.2,1,L)                    # attention (row sums)
        frac=rng.uniform(0,1,L)                   # forward share
        al=s*(1-frac); ga=s*frac
        gt=rng.uniform(0.0,0.13); at=1-gt         # determinate tail: at-gt>phs
        if np.any(np.abs(al-phs)<1e-3): continue
        v=np.array([pi0(r,al,ga,at,gt) for r in rhos])
        sg=np.sign(v); nc=np.sum(sg[1:]!=sg[:-1])
        key=(sg[0],nc); patt[key]=patt.get(key,0)+1
    print(patt)

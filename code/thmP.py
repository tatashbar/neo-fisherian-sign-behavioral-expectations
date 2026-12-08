import warnings; warnings.filterwarnings('ignore')
import numpy as np
from nf import *
rng=np.random.default_rng(11)
def Mmat(E):
    N=len(E); I=np.eye(N)
    return np.linalg.solve(phs*I-E, np.linalg.inv(phu*I-E))
def series0(E,K=4000):
    # partial sums of sum_k (E^k 1)_0 / phs^k, and local growth rate
    v=np.ones(len(E)); s=0; vals=[]
    for k in range(K):
        s+=v[0]; vals.append(v[0]); v=E@v/phs
    vals=np.array(vals); return s, vals
def base_adaptive(g,N):
    E=np.zeros((N,N))
    for n in range(N):
        for m in range(n+1): E[n,m]=g*(1-g)**(n-m)
    return E
def base_mixed(w,g,N):
    return w*np.eye(N,k=1)+(1-w)*base_adaptive(g,N)
if __name__=='__main__':
    # 1) random finite positive matrices: Keynesian-for-all-paths at impact  <=>  row-0 series converges
    agree=0; tot=0; nK=0
    for trial in range(3000):
        N=40
        E=rng.random((N,N))*(rng.random((N,N))<rng.uniform(0.02,0.3))
        # random block structure so row 0 reaches only some states
        E=E/np.maximum(E.sum(1,keepdims=True),1e-12)*rng.uniform(0.3,1.0,(N,1))
        if rng.random()<0.5: E[0]*=rng.uniform(0.2,1.2)
        E=np.clip(E,0,None)
        ev=np.linalg.eigvals(E)
        if np.min(np.abs(ev-phs))<1e-3 or np.max(np.abs(ev))>=phu: continue
        M0=Mmat(E)[0]
        keyn_all = M0.min()>=-1e-12
        # finite case: series converges iff spectral radius of the block reachable from row 0 is < phs
        A=(E>0); reach={0}; fr=[0]
        while fr:
            n=fr.pop()
            for m in np.nonzero(A[n])[0]:
                if m not in reach: reach.add(m); fr.append(m)
        S=sorted(reach); conv = np.max(np.abs(np.linalg.eigvals(E[np.ix_(S,S)])))<phs
        tot+=1; agree+= (keyn_all==conv); nK+=keyn_all
    print(f"Impact iff: {agree}/{tot} agree; Keynesian-for-all cases {nK}")
    # 2) global: all horizons Keynesian for all paths <=> r(E)<phs
    agree=0;tot=0
    for trial in range(2000):
        N=30; E=rng.random((N,N))*(rng.random((N,N))<0.2); E=E/np.maximum(E.sum(1,keepdims=True),1e-12)*rng.uniform(0.3,1.0,(N,1))
        r=np.max(np.abs(np.linalg.eigvals(E)))
        if abs(r-phs)<1e-3: continue
        tot+=1; agree+= ((Mmat(E).min()>=-1e-12)==(r<phs))
    print(f"Global iff: {agree}/{tot} agree")
    # 3) infinite-dim examples via large truncation: E = D T(a), d_n = 1-(1-theta)^{n+1}
    N=1500
    for name,B in [("adaptive g=.95",base_adaptive(.95,N)),("0.05F+0.95adaptive(.95)",base_mixed(.05,.95,N))]:
        for th in [0.5,0.7,0.8,0.95]:
            d=1-(1-th)**(np.arange(N)+1); E=d[:,None]*B
            s,vals=series0(E,K=600)
            M0=Mmat(E)[0][:N//2]
            rho=0.8; i=rho**np.arange(N); x,p=solve(E,i)
            print(f"{name}, theta={th}: e00={E[0,0]:.3f}, series term@600={vals[-1]:.2e}, min M0={M0.min():.3e} at m={M0.argmin()}, AR(.8) pi0={p[0]:.3f}")

import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import *
from first_order import pi0
rng=np.random.default_rng(3)
rhos=np.linspace(0,1,401)
# a) find and verify a multi-crossing example with finite sections
found=None
for t in range(20000):
    L=rng.integers(1,15); s=rng.uniform(0.2,1,L); fr=rng.uniform(0,1,L)
    al=s*(1-fr); ga=s*fr; gt=rng.uniform(0,0.13); at=1-gt
    if np.any(np.abs(al-phs)<1e-3): continue
    v=np.array([pi0(r,al,ga,at,gt) for r in rhos]); sg=np.sign(v)
    if np.sum(sg[1:]!=sg[:-1])>=2: found=(al,ga,at,gt,v); break
al,ga,at,gt,v=found; L=len(al); N=4000
A=np.r_[al,np.full(N-L,at)]; G=np.r_[ga,np.full(N-L,gt)]; E=np.diag(A)+np.diag(G[:-1],1)
idx=np.nonzero(np.sign(v[1:])!=np.sign(v[:-1]))[0]
print("multi-crossing example, L=",L,"crossings near rho=",rhos[idx])
for r in [0,*(rhos[idx]-0.01),*(rhos[idx]+0.01),1]:
    i=r**np.arange(N); i[0]=1; x,p=solve(E,i); print(f"  rho={r:.3f} finite={p[0]:+.5f} formula={pi0(r,al,ga,at,gt):+.5f}")
# b) sticky information over hybrid base: crossings
for w in [0.02,0.05,0.1,0.13]:
    res=[]
    for th in np.linspace(0.05,0.99,48):
        n=np.arange(300); d=1-(1-th)**(n+1)
        al=d*(1-w); ga=d*w
        if np.any(np.abs(al-phs)<1e-4): continue
        vv=np.array([pi0(r,al,ga,1-w,w) for r in rhos]); sg=np.sign(vv)
        nc=np.sum(sg[1:]!=sg[:-1]); res.append((round(th,2),int(sg[0]),int(nc),rhos[np.argmax(sg>0)] if nc else None))
    print("w=",w,"patterns",sorted(set((a,b) for _,a,b,_ in res)))
    print("   ",[(t,c) for t,_,n_,c in res if n_][:12])
# c) full-PLM learning: eigenvalues of expectations-to-outcomes map A
Am=np.array([[1,sigma],[kappa,beta+sigma*kappa]]); print("eig A",np.linalg.eigvals(Am),"1/phs,1/phu",1/phs,1/phu)

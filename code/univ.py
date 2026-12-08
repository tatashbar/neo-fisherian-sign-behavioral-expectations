import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import *
from first_order import pi0
def construct(t,Lam=1e3,delta=0.01,dlast=1e-6,w=0.05):
    L=len(t); eps=np.zeros(L); eps[0]=1/(Lam*t[0])
    for n in range(1,L): eps[n]=delta*t[n-1]/t[n]
    al=phs-eps; ga=np.full(L,delta); ga[-1]=dlast
    assert np.all(al>=0) and np.all(al+ga<=1)
    return al,ga,1-w,w
rhos=np.linspace(0,1,2001)
for roots in [(0.2,0.5,0.8),(0.1,0.3,0.5,0.7,0.9)]:
    t=np.poly(roots)[::-1]          # coefficients t_0..t_L-1 (ascending), all nonzero here
    al,ga,at,gt=construct(t)
    v=np.array([pi0(r,al,ga,at,gt) for r in rhos]); sg=np.sign(v)
    idx=np.nonzero(sg[1:]!=sg[:-1])[0]
    print("roots",roots,"coeffs",np.round(t,4),"alpha",np.round(al,4))
    print("  sign changes at rho ~",np.round(rhos[idx],3))
    N=3000; L=len(al); A=np.r_[al,np.full(N-L,at)]; G=np.r_[ga,np.full(N-L,gt)]; E=np.diag(A)+np.diag(G[:-1],1)
    for r in [0.1,0.35,0.65,0.95]:
        i=r**np.arange(N); i[0]=1; x,p=solve(E,i); print(f"  rho={r}: finite={p[0]:+.4e} formula={pi0(r,al,ga,at,gt):+.4e}")
print("--- quintic with larger scale")
roots=(0.1,0.3,0.5,0.7,0.9); t=np.poly(roots)[::-1]
al,ga,at,gt=construct(t,Lam=1e7,delta=1e-3,dlast=1e-14)
v=np.array([pi0(r,al,ga,at,gt) for r in rhos]); sg=np.sign(v); idx=np.nonzero(sg[1:]!=sg[:-1])[0]
print("  sign changes at rho ~",np.round(rhos[idx],3))
N=3000; L=len(al); A=np.r_[al,np.full(N-L,at)]; G=np.r_[ga,np.full(N-L,gt)]; E=np.diag(A)+np.diag(G[:-1],1)
for r in [0.2,0.4,0.6,0.8,0.95]:
    i=r**np.arange(N); i[0]=1; x,p=solve(E,i); print(f"  rho={r}: finite={p[0]:+.4e} formula={pi0(r,al,ga,at,gt):+.4e}")

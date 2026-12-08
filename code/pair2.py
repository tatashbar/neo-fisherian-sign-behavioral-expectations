from nf import *
from pair import fam_pair
import numpy as np
c=sigma*kappa/(beta*(phu-phs))
def limF(r,k,ws=np.pi/2): return c*((1/(1+r))*((1+r)**2/(1-2*r*np.cos(ws)+r*r))**k + 1/(phu-r))
rhos=[0.0,0.3,0.6,0.9]
for lam in [0.03,0.01,0.005]:
    a=fam_pair(lam); N=int(min(4500,40/lam+400))
    ks,e=coeffs(a,kmin=-N,kmax=N); E=build_E(ks,e,N)
    print('lam',lam,[round(solve(E,r**np.arange(N))[1][0],4) for r in rhos])
for k in [0,1,-1]: print('formula k=',k,[round(limF(r,k),4) for r in rhos])

from nf import *
import numpy as np
def famG(lam,gam):
    def a(t):
        V=lam/(1+(1-lam)*t)*(1-t)/2
        return 1/t + V*(gam-1/t)
    return a
def impact(a, rhos, N):
    ks,e=coeffs(a,kmin=-N,kmax=2); E=build_E(ks,e,N)
    return [solve(E, r**np.arange(N))[1][0] for r in rhos]
base=lambda r: sigma*kappa/beta/((phu-r)*(1+r))
rhos=[0.0,0.5,0.9]
for gam in [0.8,1.0,1.2]:
  for lam in [0.1,0.03,0.01]:
    a=famG(lam,gam); w=(winding(a,phs)[0],winding(a,phu)[0])
    N=int(min(3000,40/lam+400))
    p=impact(a,rhos,N)
    print('gam',gam,'lam',lam,'wind',w,'pi0',np.round(p,4),'D',np.round(np.array(p)/np.array([base(r) for r in rhos]),3))

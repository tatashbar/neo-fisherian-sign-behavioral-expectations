from nf import *
from famG import impact, base
import numpy as np
fams = {
 'fwdbump': lambda lam,gam: (lambda t: 1/t + (lam/(1+(1-lam)/t))*(1-1/t)/2*(gam-1/t)),
 'sqbump':  lambda lam,gam: (lambda t: 1/t + (lam/(1+(1-lam)*t))**2*((1-t)/2)**2*(gam-1/t)),
 'twosided':lambda lam,gam: (lambda t: 1/t + (lam/(1+(1-lam)*t))*(lam/(1+(1-lam)/t))*((1-t)/2)*((1-1/t)/2)*(gam-1/t)),
}
rhos=[0.0,0.5,0.9]
for name,f in fams.items():
  for gam in [1.0,1.3]:
    for lam in [0.1,0.03,0.01]:
      a=f(lam,gam); w=(winding(a,phs)[0],winding(a,phu)[0])
      N=int(min(3000,40/lam+400))
      ks,e=coeffs(a,kmin=-N,kmax=N); E=build_E(ks,e,N)
      p=[solve(E, r**np.arange(N))[1][0] for r in rhos]
      print(name,'gam',gam,'lam',lam,'a(-1)',round(a(-1+0j).real,3),'wind',w,'D',np.round(np.array(p)/np.array([base(r) for r in rhos]),3))

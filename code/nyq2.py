from nf import *
from nyq import nyq
import numpy as np
for lam in [0.3,0.1,0.03,0.01]:
    a=nyq(lam); N=int(min(3000, 40/lam+400))
    ks,e=coeffs(a,kmin=-N,kmax=2)
    E=build_E(ks,e,N)
    out=[]
    for rho in [0.0,0.3,0.6,0.9,0.98]:
        i=rho**np.arange(N); x,p=solve(E,i)
        out.append((rho, round(p[0],4)))
    print('lam',lam,'N',N, out)
print('pred lim (tau=-1):',[(rho,round(lim_pi0(rho,-1),4)) for rho in [0,0.3,0.6,0.9,0.98]])
print('MSV:',[(rho,round(msv_pi0(rho),4)) for rho in [0,0.3,0.6,0.9,0.98]])

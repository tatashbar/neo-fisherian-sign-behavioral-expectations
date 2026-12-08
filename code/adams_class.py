from nf import *
import numpy as np
rhos=[0.0,0.05,0.3,0.6,0.9,1.0]
N=600
def run(E, label):
    out=[]
    for r in rhos:
        i=(r**np.arange(N)) if r<1 else np.ones(N)
        out.append(round(solve(E,i)[1][0],4))
    print(label, dict(zip(rhos,out)))
# (1) counterexample: naive for n>=1, RE forecast at announcement (row 0)
E=np.eye(N); E[0,0]=0; E[0,1]=1
run(E,'naive + RE at date 0')
print('  closed form rho - sigma*kappa*(1-rho):',[round(r-sigma*kappa*(1-r),4) for r in rhos])
# theta-mix at date 0
for th in [0.5,0.9]:
    E=np.eye(N); E[0,0]=1-th; E[0,1]=th; run(E,f'naive + mix theta={th} at date 0')
# (2) sticky-information layer over determinate Toeplitz symbols
from nyq import nyq
rng=np.random.default_rng(3)
syms={'naive':lambda t:1+0*t,'adaptive .9':lambda t:0.9/(1-0.1*t),'nyq allpass lam=.2':nyq(0.2)}
for name,a in syms.items():
    ks,e=coeffs(a,kmin=-N,kmax=2); T=build_E(ks,e,N)
    for th in [0.2,0.6]:
        D=np.diag(1-(1-th)**(np.arange(N)+1)); run(D@T, f'sticky-info({th}) x {name}')
        run(T+th*np.diag((np.arange(N)==0)*1.0)@T, f'diagnostic({th}) on {name}')

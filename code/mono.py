from nf import *
import numpy as np
rng=np.random.default_rng(5)
found=0; minv=1e9; neg=0; tot=0
while found<40:
    nl=rng.integers(1,4); nb=rng.integers(0,4)
    lead=rng.normal(size=nl)*rng.uniform(0.2,1.5); lag=rng.normal(size=nb); gb=rng.uniform(0,0.95)
    a=lambda t,lead=lead,lag=lag,gb=gb: sum(lead[k]*t**(-(k+1)) for k in range(len(lead)))+sum(lag[k]*t**k for k in range(len(lag)))+0.3*(1-gb)/(1-gb*t)
    s=a(1+0j).real
    if abs(s)<0.2: continue
    af=lambda t,a=a,s=s: a(t)/s
    ws,ds=winding(af,phs,K=2**13); wu,du=winding(af,phu,K=2**13)
    if ws or wu or min(ds,du)<0.02: continue
    found+=1; N=500; ks,e=coeffs(af,kmin=-N,kmax=4); E=build_E(ks,e,N)
    # impact functional via one solve per basis is costly; instead solve adjoint: pi0 = row0 of inverse
    I=np.eye(N); A=np.block([[I-E,-sigma*E],[-kappa*I,I-beta*E]])
    # pi0 = e_{N}^T A^{-1} b, b=[-sigma i;0] -> w = A^{-T} e_N ; pi0 = -sigma * w[:N].i
    en=np.zeros(2*N); en[N]=1; wv=np.linalg.solve(A.T,en); kern=-sigma*wv[:N]
    for _ in range(200):
        steps=np.sort(rng.integers(0,60,size=rng.integers(1,6))); h=rng.uniform(0,1,size=len(steps))
        i=np.zeros(N)
        for st,hh in zip(steps,h): i[:st+1]+=hh   # nonincreasing nonnegative step-downs
        i=i*(rng.uniform(0.5,1.0)**np.arange(N) if rng.random()<0.5 else 1)
        v=kern@i; tot+=1; neg+= v<0; minv=min(minv,v/ i[0])
    # also: kernel sign pattern
print('monotone paths tested',tot,'negative impacts',neg,'min pi0/i0',round(minv,4))

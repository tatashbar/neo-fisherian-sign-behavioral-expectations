import numpy as np
from nf import *
rng=np.random.default_rng(7)
print("phs,phu",phs,phu)
# 1) Theorem H: random causal, horizon-dependent operators (row n weights on X_0..X_n and X_{n+1}=0 part excluded)
N=400; bad=0; worst=0
for trial in range(2000):
    E=np.zeros((N,N))
    d0=rng.uniform(-0.5,1.8)
    for n in range(N):
        dn=1-(1-d0)*np.exp(-rng.uniform(0.05,0.5)*n) if trial%2 else rng.uniform(-0.5,1.8)*np.exp(-0.1*n)+1-np.exp(-0.1*n)
        if n==0: dn=d0
        E[n,n]=dn
        if n>0:
            w=rng.dirichlet(np.ones(min(n,5))); E[n,n-len(w):n]=(1-dn)*w
    rho=rng.uniform(0,0.95); i=rho**np.arange(N)
    try: x,p=solve(E,i)
    except Exception: continue
    pred=-sigma*kappa*i[0]/(beta*(d0-phs)*(d0-phu))
    err=abs(p[0]-pred)/max(1,abs(pred)); worst=max(worst,err)
    if np.sign(p[0])!=np.sign(pred): bad+=1
print("ThmH: worst rel err",worst,"sign mismatches",bad)
# 2) Prop H2: causal Toeplitz (adaptive with contemporaneous weight g): determinacy <=> g>=2phs/(1+phs)
for g in [0.5,0.7,0.75,0.8,0.84,0.85,0.9,0.99]:
    af=lambda t,g=g: g/(1-(1-g)*t)
    w1,_=winding(af,phs); w2,_=winding(af,phu)
    print(f"g={g}: wind(a-phs)={w1}, wind(a-phu)={w2}, pi0 sign if bounded={np.sign(-1/((g-phs)*(g-phu)))}")
print("threshold 2phs/(1+phs)=",2*phs/(1+phs))
# 3) Schur / eta formula vs direct solve, random non-causal operators, one-period hike
def eta(E,ph):
    E11=E[1:,1:]; r=E[0,1:]; c=E[1:,0]
    return E[0,0]-r@np.linalg.solve(E11-ph*np.eye(len(E11)),c)
cc=sigma*kappa/(beta*(phu-phs))
mism=0; we=0; nf_=0;nk=0
for trial in range(400):
    N=300; E=np.zeros((N,N))
    for n in range(N):
        lead=rng.uniform(0,1); E[n,min(n+1,N-1)]+=lead
        E[n,n]+=rng.uniform(-0.3,0.6)*np.exp(-0.05*n)
        if n>0: E[n,n-1]+=rng.uniform(0,0.4)
    i=np.zeros(N); i[0]=1
    x,p=solve(E,i)
    br=cc*(1/(eta(E,phs)-phs)+1/(phu-eta(E,phu)))
    we=max(we,abs(br-p[0])/max(1,abs(p[0])))
    if np.sign(br)!=np.sign(p[0]): mism+=1
    if p[0]>0: nf_+=1
    else: nk+=1
print("Schur: worst rel err",we,"mismatch",mism,"fisherian",nf_,"keynesian",nk)

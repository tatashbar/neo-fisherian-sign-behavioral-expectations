from nf import *
import numpy as np
rng=np.random.default_rng(0)
K=2**14; w=2*np.pi*np.arange(K)/K; T=np.exp(1j*w)
def factor_pi0(av, rho):
    # av: symbol values on grid; WH factor of b=a-phs and bu=phu-a; returns predicted pi0
    out=0
    for ph,sgn in [(phs,1),(phu,-1)]:
        b = sgn*(av-ph)
        lb=np.log(b.astype(complex)); lb=np.unwrap(np.angle(b))*1j+np.log(np.abs(b))
        c=np.fft.fft(lb)/K   # c[m] coefficient of e^{-i m w}?  lb(w)=sum_n l_n t^n => l_n = (1/K) sum lb e^{-i n w} = c[n]
        n=np.fft.fftfreq(K,1/K).astype(int)
        l0=c[0]; lneg=sum(c[n==-m][0]*(rho**m) for m in range(1,2000))  # t^{-m} evaluated at t=1/rho -> rho^m
        out += np.exp(-(l0+lneg)).real
    return sigma*kappa/(beta*(phu-phs))*out
found=0; tried=0
while found<12 and tried<4000:
    tried+=1
    nl=rng.integers(1,4); nb=rng.integers(0,4)
    lead=rng.normal(size=nl)*rng.uniform(0.2,1.5); lag=rng.normal(size=nb)
    gb=rng.uniform(0,0.9)  # geometric lag tail
    def a(t,lead=lead,lag=lag,gb=gb):
        v=sum(lead[k]*t**(-(k+1)) for k in range(len(lead)))+sum(lag[k]*t**(k) for k in range(len(lag)))+ 0.3*gb/(1-gb*t)*(1-gb)
        return v
    s=a(1+0j).real
    if abs(s)<0.2: continue
    af=lambda t,a=a,s=s: a(t)/s
    ws,ds=winding(af,phs,K=2**14); wu,du=winding(af,phu,K=2**14)
    if ws!=0 or wu!=0 or ds<0.02 or du<0.02: continue
    found+=1
    N=600; ks,e=coeffs(af,kmin=-N,kmax=4); E=build_E(ks,e,N)
    av=af(T)
    res=[]
    for rho in [0,0.5,0.9,0.99]:
        p0=solve(E,rho**np.arange(N))[1][0]
        res.append((rho,round(p0,4),round(factor_pi0(av,rho),4)))
    print('a(-1)=',round(af(-1+0j).real,3),res)
print('tried',tried)

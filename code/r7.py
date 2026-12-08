import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import *
from first_order import pi0, g0
cc=sigma*kappa/(beta*(phu-phs))
# ---- Theorem S: closed form for sticky info over hybrid
def S_closed(phi,rho,th,w,K=400):
    q=1-th; A=1-w; m=np.arange(K+60); d=1-q**(m+1); D=d*A-phi; Dinf=A-phi
    lr=np.log(np.abs(d*Dinf/D)); sg=np.sign(d*Dinf/D)
    # P_k = prod_{m>=k}
    cl=np.cumsum(lr[::-1])[::-1]; cs=np.cumprod(sg[::-1])[::-1]
    k=np.arange(K); Pk=cs[:K]*np.exp(cl[:K])
    return -np.sum(q**k*Pk/(Dinf+q**k*w*rho))
def fam(th,w,L=400):
    n=np.arange(L); d=1-(1-th)**(n+1); return d*(1-w), d*w
err=0
for th in [0.1,0.3,0.55,0.7,0.9]:
    for w in [0.02,0.08,0.13]:
        al,ga=fam(th,w)
        for rho in [0,0.3,0.7,1.0]:
            for phi in [phs,phu]:
                a=S_closed(phi,rho,th,w); b=g0(phi,rho,al,ga,1-w,w)
                err=max(err,abs(a-b)/max(1,abs(b)))
print("Theorem S closed form vs recursion: max rel err",err)
# ---- N* = number of horizons with alpha_m < phs, and crossings
rhos=np.linspace(0,1,401); stats={}
for w in np.linspace(0.005,0.13,26):
    for th in np.linspace(0.01,0.995,150):
        al,ga=fam(th,w); Ns=int(np.sum(al<phs))
        if np.any(np.abs(al-phs)<1e-4): continue
        sg=np.sign([pi0(r,al,ga,1-w,w) for r in rhos]); nc=int(np.sum(sg[1:]!=sg[:-1]))
        key=min(Ns,3); stats.setdefault(key,[0,0]); stats[key][0]+=1; stats[key][1]=max(stats[key][1],nc)
print("by N* (3 means >=3): [count, max crossings]",stats)
# ---- Theorem B: Jensen bound vs adversarial random search
def Cbound(d,gb):
    Ks=gb/d; Ku=gb/(phu-1); Rmax=1/max(Ks,Ku); best=np.inf
    for R in np.linspace(1.0001,Rmax*0.9999,4000):
        M=(1/d)/(1-Ks*R)+(1/(phu-1))/(1-Ku*R); best=min(best,np.log(M/(beta*(phu-phs)))/np.log(R))
    return best
rng=np.random.default_rng(5)
for d in [0.05,0.1,0.2]:
    for gb in [0.5*d,0.9*d]:
        mx=0
        for t in range(6000):
            L=rng.integers(1,16)
            side=rng.random(L+1)<0.5
            dist=d+rng.exponential(0.03,L+1)
            al=np.where(side,phs-dist,phs+dist); al=np.clip(al,0,1)
            if np.any(np.abs(al-phs)<d): continue
            ga=rng.uniform(0,gb,L+1)*np.minimum(1,(1-al)/gb)
            at,gt=al[-1],ga[-1]; al,ga=al[:-1],ga[:-1]
            if abs(at-phs)<=gt or abs(phu-at)<=gt: continue
            sg=np.sign([pi0(r,al,ga,at,gt) for r in np.linspace(0,1,301)]); mx=max(mx,int(np.sum(sg[1:]!=sg[:-1])))
        print(f"d={d}, gamma_bar={gb:.3f}: Jensen bound C={Cbound(d,gb):.1f}, max crossings found={mx}")

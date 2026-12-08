import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import phs,phu
from r8d import allg
rho=np.linspace(1e-3,1,800)
def el(f): return rho*np.gradient(f,rho)/f
def condC(th,w,Ns):
    A=1-w; q=1-th; c=q**(Ns+1); D=A-phs
    kap=D/(D+w); sbar=w/(phu-A-w)
    rb=c*(A+w)/D; Ej=1/th if rb>=1 else min(1/th, rb/(1-rb))
    return kap - w*phs/(A*D)*Ej - sbar
tot={}; 
for w in np.linspace(0.005,0.133,40):
    A=1-w
    for th in np.linspace(0.01,0.995,160):
        q=1-th; n=np.arange(500); al=(1-q**(n+1))*A; ga=(1-q**(n+1))*w
        if np.any(np.abs(al-phs)<1e-5): continue
        Ns=int(np.sum(al<phs))
        if Ns<2: continue
        C=condC(th,w,Ns)>=0
        gs=allg(phs,rho,al,ga,A,w); gu=allg(phu,rho,al,ga,A,w); xi=gs-gu
        B=np.min(el(rho*np.abs(xi[Ns]))-el(gu[Ns-1]))>0
        hpos=np.all(gs[Ns]<0); eh=np.min(el(-rho*gs[Ns])-w*rho/(phu-A-w*rho))
        k=min(Ns,8); t=tot.setdefault(k,[0,0,0,0]); t[0]+=1; t[1]+=C; t[2]+=B; t[3]+= (C and not (B and eh>=-1e-9))
print("N*: [cases, condition C holds, B holds numerically, C holds but B/eh fails]",tot)

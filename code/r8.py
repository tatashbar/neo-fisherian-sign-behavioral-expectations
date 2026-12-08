import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import *
from first_order import pi0
def terms(phi,th,w,K=600):
    q=1-th; A=1-w; m=np.arange(K+80); d=1-q**(m+1); D=d*A-phi; Dinf=A-phi
    lr=np.log(np.abs(d*Dinf/D)); sg=np.sign(d*Dinf/D)
    cl=np.cumsum(lr[::-1])[::-1]; cs=np.cumprod(sg[::-1])[::-1]
    k=np.arange(K); Pk=cs[:K]*np.exp(cl[:K])
    return -q**k*Pk/Dinf, q**k*w/Dinf, Pk
def Fterms(th,w):
    bs,ts,_=terms(phs,th,w); bu,tu,_=terms(phu,th,w)
    b=np.concatenate([bs,-bu]); t=np.concatenate([ts,tu]); o=np.argsort(t); return b[o],t[o]
def F(rho,b,t): return np.sum(b/(1+t*rho))
def nsc(x,tol=0):
    s=np.sign(x[np.abs(x)>tol]); return int(np.sum(s[1:]!=s[:-1]))
if __name__=='__main__':
    stats={}; bad=[]
    for w in np.linspace(0.005,0.13,26):
        for th in np.linspace(0.01,0.995,200):
            q=1-th; n=np.arange(400); al=(1-q**(n+1))*(1-w)
            if np.any(np.abs(al-phs)<1e-6): continue
            Ns=int(np.sum(al<phs)); b,t=Fterms(th,w)
            M=np.cumsum(b); M1=nsc(M,1e-14*np.abs(b).max())
            Fv=[F(r,b,t) for r in [0,.5,1]]
            key=min(Ns,6); stats.setdefault(key,[0,0,0]); s=stats[key]; s[0]+=1; s[1]=max(s[1],M1)
            if M1>1: bad.append((th,w,Ns,M1))
    print("N*: [cases, max sign changes of left partial sums M]",stats)
    print("bad",bad[:10])

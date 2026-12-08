from r8 import *
stats={}
for w in np.linspace(0.005,0.133,27):
    for th in np.linspace(0.01,0.995,150):
        q=1-th; n_=np.arange(400); al=(1-q**(n_+1))*(1-w)
        if np.any(np.abs(al-phs)<1e-6): continue
        Ns=int(np.sum(al<phs)); b,t=Fterms(th,w)
        keep=np.abs(b)>1e-300; b,t=b[keep],t[keep]
        s=np.concatenate([np.linspace(0,50,3000),np.logspace(np.log10(50),4,400)])
        # L(s)=sum b e^{-t s}; scale to avoid overflow: compute in log-safe way
        E=-np.outer(s,t); mx=E.max(1,keepdims=True); L=(np.exp(E-mx)*b).sum(1)
        sc=nsc(L,0)
        key=min(Ns,8); st=stats.setdefault(key,[0,0]); st[0]+=1; st[1]=max(st[1],sc)
print("N*: [cases, max sign changes of L(s)]",stats)

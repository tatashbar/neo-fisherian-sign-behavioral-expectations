from r9b import *
rho=np.linspace(1e-4,1,3000)
def margins(th,w,L=None):
    A=1-w;q=1-th
    if L is None: L=int(min(20000,max(800,40/th)))
    n=np.arange(L);al=(1-q**(n+1))*A;ga=(1-q**(n+1))*w
    Ns=int(np.sum(al<phs))
    gs,dgs=allgd(phs,rho,al,ga,A,w); gu,dgu=allgd(phu,rho,al,ga,A,w)
    out={}
    for m in range(Ns,0,-1):
        xi=gs[m]-gu[m]; dxi=dgs[m]-dgu[m]; chi=1+rho*dxi/xi; eps=rho*dgu[m-1]/gu[m-1]
        R=(gs[m-1]-gu[m-1])<0
        out[m]=(chi-eps)[R].min() if R.any() else np.inf
        if m<Ns-12: break
    return Ns,out
stats={}
for w in np.linspace(0.005,0.133,40):
    for th in np.linspace(0.01,0.995,160):
        q=1-th; al=(1-q**(np.arange(5000)+1))*(1-w)
        if np.any(np.abs(al-phs)<1e-12): continue
        Ns,o=margins(th,w)
        if Ns<2: continue
        k=min(Ns,8); s=stats.setdefault(k,[0,0,0,9])
        s[0]+=1; s[1]+=o[Ns]<=0; s[2]+=any(v<=0 for v in o.values()); s[3]=min(s[3],o[Ns])
print("N*: [cases, B' fails at N*, restricted Q fails at some level, min B' margin]",stats)

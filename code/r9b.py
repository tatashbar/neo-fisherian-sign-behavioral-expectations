import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import phs,phu
def allgd(phi,rho,al,ga,at,gt):
    L=len(al); g=np.zeros((L+1,len(rho))); dg=np.zeros_like(g)
    g[L]=1/(phi-at-gt*rho); dg[L]=gt/(phi-at-gt*rho)**2
    for n in range(L-1,-1,-1):
        g[n]=(1+ga[n]*rho*g[n+1])/(phi-al[n]); dg[n]=ga[n]*(g[n+1]+rho*dg[n+1])/(phi-al[n])
    return g,dg
def Bmargin(th,w,rho,L=None):
    A=1-w;q=1-th
    if L is None: L=int(min(20000,max(800,40/th)))
    n=np.arange(L);al=(1-q**(n+1))*A;ga=(1-q**(n+1))*w
    if np.any(np.abs(al-phs)<1e-12): return None
    Ns=int(np.sum(al<phs))
    gs,dgs=allgd(phs,rho,al,ga,A,w); gu,dgu=allgd(phu,rho,al,ga,A,w)
    xi=gs[Ns]-gu[Ns]; dxi=dgs[Ns]-dgu[Ns]
    chi=1+rho*dxi/xi; eps=rho*dgu[Ns-1]/gu[Ns-1] if Ns>=1 else 0*rho
    return Ns, al[Ns]-phs, chi-eps, xi
if __name__=='__main__':
    rho=np.linspace(1e-4,1,3000)
    stats={};worst=[]
    for w in np.linspace(0.005,0.133,40):
        for th in np.linspace(0.01,0.995,160):
            r=Bmargin(th,w,rho)
            if r is None: continue
            Ns,gap,m,xi=r
            if Ns<1: continue
            k=min(Ns,8); s=stats.setdefault(k,[0,0,9]); s[0]+=1; s[1]+=m.min()<=0; s[2]=min(s[2],m.min())
            if m.min()<=0: worst.append((round(th,4),round(w,4),Ns,gap,m.min(),xi.max()))
    print("N*: [cases, (B) fails, min margin]",stats)
    for x in worst[:10]: print(x)

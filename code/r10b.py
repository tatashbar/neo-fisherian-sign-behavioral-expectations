import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import phs,phu
def gu_all(rho,al,ga,A,w):
    L=len(al); g=1/(phu-A-w*rho); dg=w/(phu-A-w*rho)**2; G=[None]*(L+1); G[L]=(g,dg)
    for n in range(L-1,-1,-1):
        g,dg=(1+ga[n]*rho*g)/(phu-al[n]), ga[n]*(g+rho*dg)/(phu-al[n]); G[n]=(g,dg)
    return G
def h_tail(rho,c,q,A,w,J):
    # h = sum_j T_j, T_j = c^j prod_{i<j}(A+x_i)/prod_{i<=j}(D+x_i), x_i=w q^i rho ; returns h (scaled log) and e(rho h)
    D=A-phs; j=np.arange(J)[:,None]; x=w*q**j*rho[None,:]
    lnum=np.vstack([np.zeros((1,len(rho))),np.cumsum(np.log(A+x[:-1]),0)])
    lden=np.cumsum(np.log(D+x),0)
    lT=j*np.log(c)+lnum-lden
    eT=1+np.vstack([np.zeros((1,len(rho))),np.cumsum(x[:-1]/(A+x[:-1]),0)])-np.cumsum(x/(D+x),0)
    mx=lT.max(0); W=np.exp(lT-mx); lh=mx+np.log(W.sum(0)); eh=(W*eT).sum(0)/W.sum(0)
    return lh,eh,W[-1]/W.sum(0)
def Bmargin2(th,w,rho):
    A=1-w;q=1-th;L=int(min(40000,max(1000,60/th)))
    n=np.arange(L);al=(1-q**(n+1))*A;ga=(1-q**(n+1))*w
    if np.any(np.abs(al-phs)<1e-13): return None
    Ns=int(np.sum(al<phs))
    if Ns<1: return None
    c=q**(Ns+1); J=int(max(2000,80/th))
    lh,eh,tailw=h_tail(rho,c,q,A,w,J)
    G=gu_all(rho,al[:Ns+5],ga[:Ns+5],A,w)  # approx tail for g^u beyond Ns+5? use full
    G=gu_all(rho,al,ga,A,w)
    g,dg=G[Ns]; gm,dgm=G[Ns-1]
    lg=np.log(g); wt=1/(1+np.exp(lg-lh))  # weight on h
    chi=wt*eh+(1-wt)*(1+rho*dg/g); eps=rho*dgm/gm
    return Ns,al[Ns]-phs,chi-eps,tailw.max()
if __name__=='__main__':
    rho=np.linspace(1e-4,1,600)
    R=[]
    for w in np.linspace(0.005,0.133,40):
        for th in np.linspace(0.01,0.995,160):
            r=Bmargin2(th,w,rho)
            if r is None or r[0]<2: continue
            R.append((th,w,r[0],r[1],r[2].min(),r[3]))
    R=np.array(R); np.save('r10b.npy',R)
    for lo,hi in [(2,7),(8,10**6)]:
        s=R[(R[:,2]>=lo)&(R[:,2]<=hi)]; f=s[s[:,4]<=0]
        print(f"N* {lo}-{hi}: cases {len(s)}, fail {len(f)}, max tail weight {s[:,5].max():.1e}")
        if len(f): print("  theta",f[:,0].min(),f[:,0].max()," w",f[:,1].min(),f[:,1].max()," gap",f[:,3].min(),f[:,3].max()," N*",f[:,2].min(),f[:,2].max()," min",f[:,4].min())

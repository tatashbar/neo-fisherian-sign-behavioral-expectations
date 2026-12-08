import numpy as np
from fv import *
def P_series(th,w,N,rho=1.0):
    A=1-w;D=A-PHS;q=1-th; a=q**(N+1)*A/D
    J=int(min(200000,max(200,np.log(1e-18)/np.log(a))))
    x=w*q**np.arange(J)*rho; f=x*PHS/((A+x)*(D+x))
    lnB=np.concatenate([[0],np.cumsum(np.log((1+x/A)/(1+x/D)))[:-1]])-np.log(D+x)
    eB=-np.concatenate([[0],np.cumsum(f)[:-1]])-x/(D+x)
    lw=np.arange(J)*np.log(a)+lnB; wts=np.exp(lw-lw.max())
    return 1+(wts*eB).sum()/wts.sum()
def mbar1(th,w,N):
    A=1-w;q=1-th; cs=1.;cu=1.;num=0;den=0
    for k in range(N):
        al=A*(1-q**(k+1)); ga=w*(1-q**(k+1))
        cs/= (PHS-al); cu/=(PHU-al); d=cs-cu; num+=k*d; den+=d; cs*=ga; cu*=ga
    return num/den
def testB(th,w):
    A=1-w;D=A-PHS;q=1-th;u=-np.log(q)
    N=int((A*(1-q**(np.arange(5000)+1))<PHS).sum())
    f=w*PHS/((A+w)*(D+w)); Iw=np.log(A*(D+w)/(D*(A+w)))
    lowerP=D/(D+w)-f-Iw/u
    mb=mbar1(th,w,N) if N>=1 else 0
    return N, N-1-mb+lowerP, lowerP, mb
if __name__=='__main__':
    import sys
    TH=np.linspace(0.03,0.61,581); W=np.linspace(0.0005,WMAX,134)
    tot={};okc={}; bt=bo=0; worst={}; viol=0; rng=np.random.default_rng(0)
    for th in TH:
        for w in W:
            N,v,lp,mb=testB(th,w)
            if N<2: continue
            if rng.random()<0.02:
                Ps=P_series(th,w,N); viol+= lp>Ps+1e-9
            tot[N]=tot.get(N,0)+1; okc[N]=okc.get(N,0)+(v>0)
            if w>=0.09 and N<=5:
                bt+=1; bo+=(v>0)
                if N not in worst or v<worst[N][0]: worst[N]=(v,th,w)
    print('bound violations vs exact series (2% sample):',viol)
    print('band (w>=0.09, N* 2-5): test B holds at %d of %d grid points'%(bo,bt))
    for N in sorted(tot)[:10]: print('N*',N,'holds %.3f of %d'%(okc[N]/tot[N],tot[N]))
    for N in sorted(worst): print('band N*',N,'min value %.4f at theta %.4f w %.4f'%worst[N])

def lowerP2(th,w,N,K=8,rho=1.0):
    A=1-w;D=A-PHS;q=1-th; a=q**(N+1)*A/D
    s0=q**(N+1)*(A+w*rho)/(D+w*q*rho); sb=max(s0,a)
    if sb>=1: return -np.inf
    i=np.arange(K); x=w*q**i*rho; f=x*PHS/((A+x)*(D+x))
    S=(f*sb**(i+1)).sum()+(PHS*w*rho/(A*D))*q**K*sb**(K+1)/(1-sb*q)
    return D/(D+w*rho)-S
def testB2(th,w):
    A=1-w;D=A-PHS;q=1-th;u=-np.log(q)
    N=int((A*(1-q**(np.arange(5000)+1))<PHS).sum())
    f=w*PHS/((A+w)*(D+w)); Iw=np.log(A*(D+w)/(D*(A+w)))
    lp=max(D/(D+w)-f-Iw/u, lowerP2(th,w,N))
    mb=mbar1(th,w,N) if N>=1 else 0
    return N, N-1-mb+lp, lp, mb

def lowerP3(th,w,rho=1.0):
    A=1-w;D=A-PHS;q=1-th
    x=w*rho*q**np.arange(4000); return 1-(x*PHS/((A+x)*(D+x))).sum()
def testB3(th,w):
    A=1-w;D=A-PHS;q=1-th
    N=int((A*(1-q**(np.arange(5000)+1))<PHS).sum())
    mb=mbar1(th,w,N) if N>=1 else 0
    l2=testB2(th,w)[2]; l3=lowerP3(th,w)
    return N, N-1-mb+max(l2,l3), N-1-mb+l2, N-1-mb+l3

def lowerP4(th,w,N,rho=1.0,J=6000):
    A=1-w;D=A-PHS;q=1-th; a=q**(N+1)*A/D
    s0=q**(N+1)*(A+w*rho)/(D+w*q*rho); sb=max(s0,a)
    if sb>=1: return -np.inf
    j=np.arange(J); x=w*rho*q**j; f=x*PHS/((A+x)*(D+x))
    T=D/(D+x)-np.concatenate([[0],np.cumsum(f)[:-1]])
    g=(1-sb)*sb**j
    return (g*T).sum()+T[-1]*sb**J

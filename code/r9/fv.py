import numpy as np
beta,kap=0.99,0.1
bb=1+beta+kap; dsc=np.sqrt(bb**2-4*beta); PHS=(bb-dsc)/(2*beta); PHU=(bb+dsc)/(2*beta); WMAX=(1-PHS)/2
def margin(th,w,rho,M=400):
    """vectorized in rho: returns N, P_N=e(rho h_N), mbar(rho), via forward-mode derivative"""
    A=1-w;q=1-th;D=A-PHS
    n=np.arange(M+2); al=A*(1-q**(n+1)); ga=w*(1-q**(n+1)); N=int((al<PHS).sum())
    h=1/(D+w*rho); dh=-w/(D+w*rho)**2
    for k in range(M,N-1,-1):
        h,dh=(1-ga[k]*rho*h)/(al[k]-PHS), -ga[k]*(h+rho*dh)/(al[k]-PHS)
    P=1+rho*dh/h
    cs=1.;cu=1.;num=0;den=0
    for k in range(N):
        cs=cs/(PHS-al[k]); cu=cu/(PHU-al[k]); d=cs-cu
        num=num+k*d*rho**k; den=den+d*rho**k; cs*=ga[k]; cu*=ga[k]
    return N,P,num/den

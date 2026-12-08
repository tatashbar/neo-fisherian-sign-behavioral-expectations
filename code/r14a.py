# Explicit theta0: every o(1) term bounded.  Two cases (low+gap = theta*A*q^N*):
#  U: low >= theta A q^N*/2  -> need Lambda* > 0  (single crossing)
#  E/X: gap >= theta A q^N*/2 -> need ln low2 < ln low1 (F>0)
import numpy as np
from scipy.integrate import quad
from r13d import phs,phu,L
G=1/(phu-1)
def kappa(w):
    A=1-w; D=A-phs
    return -quad(lambda y: np.log(w*(1-y)/(A*y-D))/y, D/A,1,limit=500,points=[(D/A+1)/2])[0]
def Jf(w):
    A=1-w; D=A-phs
    return quad(lambda x: np.log(A*(D+x)/(D*(A+x)))/x, 0,w,limit=200)[0]
def margins(th,w,kap,J):
    A=1-w; D=A-phs; ell=np.log(A/D)
    Rmin=(phu-phs-phs*th*w*G)/(phs*phu)
    if Rmin<=0 or phs-2*th*A<=0: return -1,-1
    lKub=-kap*(1-th)/th+np.log(phs/w)+1-np.log(th)+th/(2*(1-th))+max(0,np.log(th*A*A/(w*(phs-th*A))))
    a1=th*w/(phs-2*th*A)**2
    top=2*np.exp(lKub)/(th*D)
    LamU=L*(1-th)/th-1-w*(1+phs)/(1-phs)-0.5*(ell/th)**2*(a1+top)/Rmin
    Iw=np.log(A*(D+w)/(D*(A+w)))
    lP=-J/th-Iw
    l1=lP+np.log(A*D*D*th*th/(2*w*phs))
    l2=lKub+np.log(2*w/(th*D*Rmin))
    return LamU,l1-l2
if __name__=='__main__':
    ws=np.linspace(2e-4,0.1335,1500)
    K=np.array([kappa(w) for w in ws]); J=np.array([Jf(w) for w in ws])
    print('min kappa-J = %.4f at w=%.4f'%((K-J).min(),ws[(K-J).argmin()]))
    ths=np.concatenate([np.geomspace(1e-5,0.01,200),np.linspace(0.01,0.2,1901)])
    first_fail=None; rows=[]
    for th in ths:
        mU=1e9; mE=1e9
        for w,k,j in zip(ws,K,J):
            a,b=margins(th,w,k,j); mU=min(mU,a); mE=min(mE,b)
        rows.append((th,mU,mE))
        if first_fail is None and (mU<=0 or mE<=0): first_fail=(th,mU,mE)
    rows=np.array(rows)
    for th in [1e-5,1e-4,1e-3,0.005,0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08]:
        i=np.argmin(abs(rows[:,0]-th)); print('theta=%.5f  min Lambda*_lb=%.2f  min ln(low1/low2)=%.2f'%tuple(rows[i]))
    print('first failure', first_fail)

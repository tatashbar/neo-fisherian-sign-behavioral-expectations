# Rigorous w-step for theta <= 0.03.
# Closed forms:  kappa(w) = ell*ln(phis/w) + pi^2/6 - Li2(c) + Li2(1-1/c),  c=D/A, ell=ln(1/c)
#                J(w)     = Li2(-w/A) - Li2(-w/D)
# Reductions (proved in section 21.2):
#   margin_U(theta) >= beta/theta - 1 - w(1+phis)/(1-phis), with beta = bracket at theta=0.03 (each piece monotone in theta)
#   margin_E(theta) >= (kappa-J)/0.03 - 4 ln(1/0.03) + B,   since a/theta - 4 ln(1/theta) decreases for theta < a/4
import mpmath as mp
from mpmath import iv
mp.mp.dps=30; iv.dps=30
from scipy.integrate import quad
import numpy as np
bb=1+mp.mpf('0.99')+mp.mpf('0.1'); dsc=mp.sqrt(bb**2-4*mp.mpf('0.99'))
phs_=(bb-dsc)/(2*mp.mpf('0.99')); phu_=(bb+dsc)/(2*mp.mpf('0.99'))
eps=mp.mpf(10)**-25
PHS=iv.mpf([phs_-eps,phs_+eps]); PHU=iv.mpf([phu_-eps,phu_+eps])
L=-iv.log(1-PHS)
WMAX=(1-phs_)/2
def kappa_pt(w):
    A=1-w; D=A-phs_; c=D/A; ell=-mp.log(c)
    return ell*mp.log(phs_/w)+mp.pi**2/6-mp.polylog(2,c)+mp.polylog(2,1-1/c)
def J_pt(w):
    A=1-w; D=A-phs_
    return mp.polylog(2,-w/A)-mp.polylog(2,-w/D)
# sanity check vs quadrature
for w in [0.01,0.07,0.13]:
    A=1-w; D=A-float(phs_)
    kq=-quad(lambda y: np.log(w*(1-y)/(A*y-D))/y, D/A,1,limit=500,points=[(D/A+1)/2])[0]
    jq=quad(lambda x: np.log(A*(D+x)/(D*(A+x)))/x,0,w)[0]
    print('w=%.2f kappa closed %.10f quad %.10f | J closed %.10f quad %.10f'%(w,kappa_pt(w),kq,J_pt(w),jq))
def kappa_lo(w1,w2):
    # ell increasing in w, ln(phis/w) decreasing & positive; -Li2(c) increasing in w; Li2(1-1/c) decreasing in w
    c1=(1-w1-phs_)/(1-w1); c2=(1-w2-phs_)/(1-w2)
    return (-mp.log(c1))*mp.log(phs_/w2)+mp.pi**2/6-mp.polylog(2,c1)+mp.polylog(2,1-1/c2)-eps
def J_hi(w1,w2): return J_pt(w2)+eps   # J increasing in w
TH=mp.mpf('0.03')
def check(w1,w2):
    w=iv.mpf([w1,w2]); A=1-w; D=A-PHS; th=iv.mpf(TH)
    ell=iv.log(A/D)
    G=1/(PHU-1)
    Rmin=(PHU-PHS-PHS*th*w*G)/(PHS*PHU)
    kap=kappa_lo(w1,w2); J=J_hi(w1,w2)
    # lKub at theta=0.03 (upper bound), used in both margins
    pos=iv.log(th*A*A/(w*(PHS-th*A))) if w1>0 else iv.mpf([-mp.inf,mp.inf])
    posb=max(mp.mpf(0),pos.b)
    lK=-kap*(1-TH)/TH+iv.log(PHS/w).b+1-mp.log(TH)+TH/(2*(1-TH))+posb
    # U: bracket beta (lower bound)
    a1coef=(ell**2*w/((PHS-2*th*A)**2*Rmin)).b
    topcoef=(ell**2/(th**2*D*Rmin)).b*mp.exp(lK)
    beta=(L*(1-TH)).a-a1coef/2-topcoef
    mU=beta/TH-1-(w*(1+PHS)/(1-PHS)).b
    # E: margin at theta=0.03 with theta-bounded remainder B
    Iw=iv.log(A*(D+w)/(D*(A+w))).b
    l1=-J/TH-Iw+iv.log(A*D*D*th*th/(2*w*PHS)).a
    l2=lK+iv.log(2*w/(th*D*Rmin)).b
    mE=l1-l2
    lo=lambda z: z.a if hasattr(z,'a') else z
    return lo(mU),lo(mE),lo(kap-J)
if __name__=='__main__':
    # geometric w-boxes from 1e-12 to WMAX
    edges=[mp.mpf(10)**-12]
    while edges[-1]<WMAX:
        edges.append(min(edges[-1]*mp.mpf('1.01'),WMAX) if edges[-1]<0.01 else min(edges[-1]+mp.mpf('0.0002'),WMAX))
    worst=(1e9,None,1e9,None,1e9)
    for w1,w2 in zip(edges[:-1],edges[1:]):
        mU,mE,a=check(w1,w2)
        if mU<worst[0]: worst=(mU,w1,worst[2],worst[3],worst[4])
        if mE<worst[2]: worst=(worst[0],worst[1],mE,w1,worst[4])
        worst=(worst[0],worst[1],worst[2],worst[3],min(worst[4],a))
    print('boxes',len(edges)-1)
    print('min margin U %.3f (w~%.3g)   min margin E %.3f (w~%.3g)   min kappa-J %.4f'%(float(worst[0]),float(worst[1]),float(worst[2]),float(worst[3]),float(worst[4])))

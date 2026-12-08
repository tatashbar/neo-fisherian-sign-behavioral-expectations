from nf import *
import numpy as np
def fam_pair(lam, gam=1.0, gp=1.0, ws=np.pi/2, lp=None, fwd_pair=False):
    lp = lam if lp is None else lp
    e=np.exp(1j*ws)
    def raw(t):
        nyq = (lam/(1+(1-lam)/t))*(1-1/t)/2*(gam-1/t)          # forward Nyquist bump (orientation -1)
        if fwd_pair:
            V = lp/(1-(1-lp)*e/t)
        else:
            V = lp/(1-(1-lp)*np.conj(e)*t)                       # backward bump peaked at t=e
        Vc = np.conj(V) if False else None
        # real version: V(t)+conj(V(conj t)) 
        def Vf(tt): return lp/(1-(1-lp)*np.conj(e)*tt) if not fwd_pair else lp/(1-(1-lp)*e/tt)
        Vr = Vf(t)+np.conj(Vf(np.conj(t)))
        return 1/t + nyq + Vr*(gp-1/t)
    s=raw(np.array([1+0j]))[0].real
    return lambda t: raw(t)/s
for fp in [False, True]:
  for lam in [0.1,0.03]:
    a=fam_pair(lam, fwd_pair=fp)
    print('fwd_pair',fp,'lam',lam,'a(1)',round(a(np.array([1+0j]))[0].real,4),'wind',winding(a,phs),winding(a,phu))

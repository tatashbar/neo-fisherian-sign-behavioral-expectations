# Small-theta constants: kappa(w) = -int_{D/A}^1 ln[w(1-y)/(Ay-D)] dy/y  vs I(w)=ln[A(D+w)/(D(A+w))];
# and upper constant  c(w) = ln(A/D)^2 * w /(phis^2 * R0) vs L=-ln(1-phis)
import numpy as np
from scipy.integrate import quad
from r13d import phs,phu,L
R0=(phu-phs)/(phs*phu)
print('L=%.4f R0=%.4f'%(L,R0))
worst1=1e9; worst2=1e9
for w in np.linspace(1e-4,0.1335,400):
    A=1-w; D=A-phs
    f=lambda y: np.log(w*(1-y)/(A*y-D))/y
    kap=-quad(f,D/A,1,limit=400,points=[(D/A+1)/2])[0]
    I=quad(lambda x: np.log(A*(D+x)/(D*(A+x)))/x,0,w)[0]  # J(w): theta ln P(1) -> -J(w)
    c=np.log(A/D)**2*w/(2*phs**2*R0)  # factor 1/2 from a'(1) <= N*(N*-1)/2*max
    worst1=min(worst1,kap-I); worst2=min(worst2,L-c)
    if abs(w-0.1335)<4e-4 or abs(w-0.05)<2e-4: print('w=%.4f kappa=%.3f I=%.3f  c=%.3f'%(w,kap,I,c))
print('min(kappa-J)=%.3f   min(L-c)=%.3f'%(worst1,worst2))

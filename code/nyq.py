from nf import *
import numpy as np, sys
def nyq(lam):
    def a(t):
        W=lam/(1+(1-lam)*t)
        return 1/t + W*(1-1/t)
    return a
for lam in [0.3,0.1,0.03]:
    a=nyq(lam)
    print('lam',lam,'a(1)',a(1+0j).real,'a(-1)',a(-1+0j).real,'wind',winding(a,phs)[0],winding(a,phu)[0], 'mindist', winding(a,phs)[1])

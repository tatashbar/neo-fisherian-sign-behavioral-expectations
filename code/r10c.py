import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import phs,phu
from first_order import g0
from scipy.optimize import brentq
def Fval(rho,th,w,L=None):
    A=1-w;q=1-th;L=L or int(max(600,60/th)); n=np.arange(L);al=(1-q**(n+1))*A;ga=(1-q**(n+1))*w
    return g0(phs,rho,al,ga,A,w)-g0(phu,rho,al,ga,A,w)
def rstar(th,w):
    f0=Fval(1e-9,th,w); f1=Fval(1.0,th,w)
    if f0<=0: return np.nan,'F'   # Fisherian at all
    if f1>0: return np.inf,'K'
    return brentq(lambda r:Fval(r,th,w),1e-9,1.0,xtol=1e-10),'T'
ths=np.linspace(0.2,0.95,61); ws=np.linspace(0.01,0.13,25)
RS=np.full((len(ws),len(ths)),np.nan); typ=np.empty((len(ws),len(ths)),dtype=object)
for i,w in enumerate(ws):
    for j,th in enumerate(ths):
        RS[i,j],typ[i,j]=rstar(th,w)
np.save('r10c.npy',RS)
fin=np.isfinite(RS)
dth=np.diff(RS,axis=1); dw=np.diff(RS,axis=0)
m1=fin[:,1:]&fin[:,:-1]; m2=fin[1:]&fin[:-1]
print("threshold cases:",fin.sum(),"of",RS.size, " K-all:",(typ=='K').sum()," F-all:",(typ=='F').sum())
print("d rho*/d theta: >0",(dth[m1]>0).sum()," <0",(dth[m1]<0).sum())
print("d rho*/d w   : >0",(dw[m2]>0).sum()," <0",(dw[m2]<0).sum())
for i in range(0,len(ws),4):
    print(f"w={ws[i]:.3f}: ", " ".join(f"{x:.2f}" if np.isfinite(x) else (' K ' if t=='K' else ' F ') for x,t in zip(RS[i,::6],typ[i,::6])))
print("thetas:",np.round(ths[::6],3))

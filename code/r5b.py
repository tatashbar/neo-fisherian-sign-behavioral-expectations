import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import *
from first_order import pi0
rhos=np.linspace(0,1,201); n=np.arange(300); cnt={}; tot=0
for w in np.linspace(0.005,0.13,26):
    for th in np.linspace(0.01,0.995,300):
        d=1-(1-th)**(n+1); al=d*(1-w); ga=d*w
        if np.any(np.abs(al-phs)<1e-4): continue
        sg=np.sign([pi0(r,al,ga,1-w,w) for r in rhos]); nc=int(np.sum(sg[1:]!=sg[:-1]))
        k=(int(sg[0]),nc, int(sg[-1])); cnt[k]=cnt.get(k,0)+1; tot+=1
print(tot,cnt)

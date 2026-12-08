import numpy as np
from fv import *
rng=np.random.default_rng(1); rows=[]
rho=np.linspace(1e-3,1,4000)
for t in range(1500):
    th=rng.uniform(0.2,0.61); w=rng.uniform(0.09,WMAX)
    N,P,mb=margin(th,w,rho)
    if N<2 or N>5: continue
    v=N-1+P-mb; k=v.argmin(); rows.append((th,w,N,v[k],rho[k]))
rows=np.array(rows); np.save('scan3.npy',rows)
for N in range(2,6):
    s=rows[rows[:,2]==N]; k=s[:,3].argmin()
    print('N*',N,'cases',len(s),'min %.4f at theta %.3f w %.4f rho %.3f | share>0 %.3f'%(s[k,3],s[k,0],s[k,1],s[k,4],(s[:,3]>0).mean()))
print('total',len(rows))

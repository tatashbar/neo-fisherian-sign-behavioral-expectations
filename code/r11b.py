import numpy as np, warnings; warnings.filterwarnings('ignore')
exec(open('r11a.py').read().split("rho=np.linspace")[0].replace("return Ns, R.min()","return Ns, eR.max(), eh.min(), (eh-(mbar-(Ns-1))).min(), R.min()  #"))
rho=np.linspace(1e-3,1,400)
rows=[]
for w in np.linspace(0.005,0.133,30):
    for th in np.linspace(0.01,0.995,120):
        r=pieces(th,w,rho)
        if r is None: continue
        rows.append((th,w)+tuple(r[:4]))
R=np.array(rows)
for k in [1,2,3,4,6,8,12,20,40,80,150]:
    s=R[(R[:,2]>=k)&(R[:,2]<(k*1.5 if k>3 else k+1))]
    if len(s): print(f"N* in [{k},..): n={len(s)} max e(R)={s[:,3].max():.3f}  min e(rho h)={s[:,4].min():.3f}  min (eh - mbar + N*-1)={s[:,5].min():.3f}  theta range {s[:,0].min():.3f}-{s[:,0].max():.3f}")

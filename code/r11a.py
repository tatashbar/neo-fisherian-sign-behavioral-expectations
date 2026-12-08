import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import phs,phu
from r10b import h_tail, gu_all
def pieces(th,w,rho):
    A=1-w;q=1-th;L=int(min(40000,max(1000,60/th))); n=np.arange(L);al=(1-q**(n+1))*A;ga=(1-q**(n+1))*w
    Ns=int(np.sum(al<phs))
    if Ns<1 or np.any(np.abs(al-phs)<1e-14): return None
    # positive part coefficients c^s_n, n<Ns and c^u_n all n (log-safe for c^s)
    lcs=np.cumsum(np.log(np.r_[1,ga[:Ns-1]]))-np.cumsum(np.log(phs-al[:Ns]))
    lcu=np.cumsum(np.log(np.r_[1,ga[:L-1]]))-np.cumsum(np.log(phu-al[:L]))
    G=gu_all(rho,al,ga,A,w); gu0,dgu0=G[0]
    nn=np.arange(Ns)[:,None]; lr=np.log(rho)[None,:]
    a_s=np.exp(lcs[:,None]+nn*lr).sum(0); da_s=(nn*np.exp(lcs[:,None]+nn*lr)).sum(0)  # rho*a_s'
    R=a_s-gu0; eR=(da_s-rho*dgu0)/R
    d=np.exp(lcs[:,None]+nn*lr)-np.exp(lcu[:Ns,None]+nn*lr); mbar=(nn*d).sum(0)/d.sum(0)
    c=q**(Ns+1); lh,eh,_=h_tail(rho,c,q,A,w,int(max(2000,80/th)))
    return Ns, R.min(), (Ns-1+eh-eR).min(), eh.min(), (eh-(mbar-(Ns-1))).min(), eR.max()-(Ns-1)
rho=np.linspace(1e-3,1,400)
out={}
for w in np.linspace(0.005,0.133,30):
    for th in np.linspace(0.01,0.995,120):
        r=pieces(th,w,rho)
        if r is None: continue
        Ns,Rmin,marg,ehmin,r2,eRx=r
        k=min(Ns,8); o=out.setdefault(k,[0,9,9,0,0,-9]); o[0]+=1; o[1]=min(o[1],Rmin); o[2]=min(o[2],marg); o[3]+=ehmin<0; o[4]+=r2<=0; o[5]=max(o[5],eRx)
print("N*: [cases, min R, min factor-margin, #e(rho h)<0, #route-ii fails, max e(R)-(N*-1)]")
for k in sorted(out): print(k,np.round(out[k],4))

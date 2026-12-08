import numpy as np, warnings; warnings.filterwarnings('ignore')
from nf import phs,phu
def allg(phi,rho,al,ga,at,gt):
    L=len(al); g=np.zeros((L+1,len(rho))); g[L]=1/(phi-at-gt*rho)
    for n in range(L-1,-1,-1): g[n]=(1+ga[n]*rho*g[n+1])/(phi-al[n])
    return g
if __name__=='__main__':
    rho=np.linspace(1e-4,1,2001)
    viol={}; ex=[]
    for w in np.linspace(0.005,0.13,26):
        for th in np.linspace(0.01,0.995,120):
            q=1-th; n=np.arange(400); al=(1-q**(n+1))*(1-w); ga=(1-q**(n+1))*w
            if np.any(np.abs(al-phs)<1e-6): continue
            Ns=int(np.sum(al<phs)); 
            gs=allg(phs,rho,al,ga,1-w,w); gu=allg(phu,rho,al,ga,1-w,w)
            xi=(gs-gu)/(phu-phs); r=xi/gu
            for m in range(max(Ns-1,0),min(Ns+30,399)):
                s=ga[m]*rho*gu[m+1]; K=s/(1+s)*r[m+1]
                neg=r[m+1]<0
                inc=np.any((np.diff(K)>1e-12*np.abs(K).max())&neg[1:])
                key='K_m dec (m>=N*-1)'; viol.setdefault(key,[0,0]); viol[key][0]+=1; viol[key][1]+=inc
                if inc and len(ex)<15: i=np.where((np.diff(K)>1e-12*np.abs(K).max())&neg[1:])[0]; ex.append((round(th,3),round(w,3),Ns,m,len(i),rho[i[0]],K[i[0]],K[i[0]+1],np.abs(K).max()))
                # also r_n monotone for n>=N*?
                if m>=Ns:
                    key2='r_m<0 all'; viol.setdefault(key2,[0,0]); viol[key2][0]+=1; viol[key2][1]+= np.any(r[m]>=0)
    print(viol)
    for e in ex: print(e)

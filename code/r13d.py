# Uniform criterion Lambda(theta,w): sufficient for single crossing, valid for every gap.
import numpy as np
beta=.99;sig=1;kap=.1
bb=1+beta+sig*kap; disc=np.sqrt(bb**2-4*beta)
phs=(bb-disc)/(2*beta); phu=(bb+disc)/(2*beta)
L=-np.log(1-phs)
def quant(th,w):
    A=1-w; q=1-th; D=A-phs; G=1/(phu-A-w); u=-np.log(q)
    n=np.arange(int(60/th)+50); al=(1-q**(n+1))*A; ga=(1-q**(n+1))*w
    Ns=int(np.sum(al<phs))
    if Ns<1: return None
    a0=th*A; g0=th*w
    Rmin=(phu-phs-(phs-a0)*g0*G)/((phs-a0)*(phu-a0))
    lK=np.sum(np.log(ga[:Ns])-np.log(phs-al[:Ns]))
    gap=al[Ns]-phs; low=phs-al[Ns-1]
    g=0.
    for m in range(Ns-1,-1,-1): g=(1+ga[m]*g)/(phs-al[m])
    Delta=g-1/(phs-al[0])
    Lam=L/u-1-w*(1+phs)/(1-phs)-(Ns-1)*Delta/Rmin
    exclL = np.log(gap*Rmin)>lK
    return Ns,gap,low,Lam,exclL,Delta
if __name__=='__main__':
    import collections
    ws=np.linspace(1e-3,0.1334,200); ths=np.linspace(0.0025,0.6,2000)
    tot=collections.Counter(); unc=collections.Counter(); lam=collections.Counter(); ex=collections.Counter()
    worst={}
    for th in ths:
        for w in ws:
            r=quant(th,w)
            if r is None: continue
            Ns,gap,low,Lam,exc,Delta=r
            b=min(Ns,30); tot[b]+=1
            if Lam>0: lam[b]+=1
            if exc: ex[b]+=1
            if not(Lam>0 or exc):
                unc[b]+=1
                if b not in worst or low<worst[b][0]: worst[b]=(low,th,w,gap)
    print('N* total LambdaOK LemmaL-excl uncovered')
    for b in sorted(tot): print(b,tot[b],lam[b],ex[b],unc[b], worst.get(b))

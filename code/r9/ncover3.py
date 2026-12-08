# Round 12: corner tables for the cells N* = N, using only hand-proved monotone tests:
#   H  (Theorem H), M (Lemma M with P >= max(1-G, B4) and the exact max of mbar over corner weights),
#   T4 (Lemma E(c), lower edge), T3 (Lemma X).
import numpy as np, sys
from fv import PHS,PHU,WMAX
def G(th,w): A=1-w;D=A-PHS; return w*PHS/(1-PHS)+np.log(A*(1-PHS)/D)/(-np.log(1-th))
al=lambda n,th,w:(1-w)*(1-(1-th)**(n+1))
def B4(N,ta,tb,wb,J=4000):
    # lower bound for P_N on the rectangle: geometric weights with s = sup of s_j, terms T_j at (ta,wb)
    A=1-wb;D=A-PHS;q=1-ta
    s=max(q**(N+1)*A/D, q**(N+1)/(1-PHS-wb*tb))
    if s>=1: return -np.inf
    j=np.arange(J); x=wb*q**j; f=x*PHS/((A+x)*(D+x)); T=D/(D+x)-np.concatenate([[0],np.cumsum(f)[:-1]])
    Tinf=1-f.sum()-wb*PHS*q**J/(A*D*ta)
    return ((1-s)*s**j*T).sum()+s**J*Tinf
def lnP_lo(th,w,M=3000):
    A=1-w;D=A-PHS;q=1-th;x=w*q**np.arange(M)
    return -(np.log1p(x/D)-np.log1p(x/A)).sum()-w*q**M*PHS/(A*D*th)
def mbar_up(N,ta,tb,wa,wb):
    gmin=lambda m: wa*(1-(1-ta)**(m+1)); gmx=lambda m: wb*(1-(1-tb)**(m+1))
    dmin=lambda m: PHS-al(m,tb,wa); dmax=lambda m: PHS-al(m,ta,wb)
    amin=lambda m: al(m,ta,wb); amax=lambda m: al(m,tb,wa)
    lo=[];hi=[]; cl=1.;ch=1.; pl=1.;ph=1.
    for n in range(N):
        if dmin(n)<=0: return np.inf
        cl/=dmax(n); ch/=dmin(n)
        ph*=(PHS-amin(n))/(PHU-amin(n)); pl*=(PHS-amax(n))/(PHU-amax(n))
        lo.append(cl*(1-ph)); hi.append(ch*(1-pl))
        cl*=gmin(n); ch*=gmx(n)
    lo=np.array(lo); hi=np.array(hi); n=np.arange(N)
    return max(((n*np.where(n<c,lo,hi)).sum()/np.where(n<c,lo,hi).sum()) for c in range(N+1))
def test(N,ta,tb,wa,wb):
    if al(N,tb,wa)<PHS or al(N-1,ta,wb)>=PHS: return 'empty',0
    Gm=G(ta,wb)
    if Gm<=1: return 'H',1-Gm
    mb=mbar_up(N,ta,tb,wa,wb)
    if np.isfinite(mb):
        m=N-1+max(1-Gm,B4(N,ta,tb,wb))-mb
        if m>0: return 'M',m
    A=1-wb; D=A-PHS; gapmin=al(N,ta,wb)-PHS
    if gapmin<=0: return None,0
    lowmax=PHS-al(N-1,ta,wb); P1=np.exp(lnP_lo(ta,wb))
    lhs=lowmax*wb*PHS/(A*D*ta*gapmin)
    if lhs<P1: return 'T4',P1/lhs-1
    lowmin=PHS-al(N-1,tb,wa)
    if lowmin>0 and N>=2:
        gmx=lambda m: wb*(1-(1-tb)**(m+1)); dmin=lambda m: PHS-al(m,tb,wa)
        Km=np.prod([gmx(m)/dmin(m) for m in range(N-1)])
        a0=al(0,ta,wb); Rmin=(PHU-PHS-(PHS-a0)*wb*tb/(PHU-1))/((PHS-a0)*(PHU-al(0,tb,wa)))
        rhs=Km*max(gmx(N-1)/gapmin-1,0)
        if lowmin*Rmin>rhs: return 'T3',(lowmin*Rmin/rhs-1 if rhs>0 else np.inf)
    return None,0
def cover(N,ta,tb,wa,wb,d,out,maxd):
    r,m=test(N,ta,tb,wa,wb)
    if r: out.append((ta,tb,wa,wb,r,m)); return
    if d>=maxd: out.append((ta,tb,wa,wb,'FAIL',0)); return
    tm=(ta+tb)/2; wm=(wa+wb)/2
    for a,b,c,e in [(ta,tm,wa,wm),(tm,tb,wa,wm),(ta,tm,wm,wb),(tm,tb,wm,wb)]: cover(N,a,b,c,e,d+1,out,maxd)
# usage: python3 ncover3.py N1 N2 MAXD   writes ncover3_N1_N2.pkl (rows for N* = N1..N2).
# The tables of the paper were made with bisection depth MAXD = 15:
#   python3 ncover3.py 2 7 15     ->  ncover3_2_7.pkl
#   python3 ncover3.py 8 12 15    ->  ncover3_8_12.pkl  (the N* = 12 rows are not used and contain FAIL rows)
if __name__=='__main__':
    from collections import Counter
    import pickle
    res={}
    for N in range(int(sys.argv[1]),int(sys.argv[2])+1):
        out=[]; cover(N,0.03,0.62,0.0,WMAX,0,out,int(sys.argv[3])); res[N]=out
        c=Counter(r[4] for r in out); fa=[r for r in out if r[4]=='FAIL']
        ne=[r for r in out if r[4] not in ('empty','FAIL')]
        print('N*',N,dict(c),'rows',len(ne),'min margin %.4f'%min(r[5] for r in ne),'fail area %.2e'%sum((r[1]-r[0])*(r[3]-r[2]) for r in fa),flush=True)
    pickle.dump(res,open('ncover3_%s_%s.pkl'%(sys.argv[1],sys.argv[2]),'wb'))

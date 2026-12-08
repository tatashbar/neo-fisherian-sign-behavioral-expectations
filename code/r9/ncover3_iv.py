# Round 13: rigorous re-check of every row of the round-12 corner tables in interval arithmetic
# (mpmath.iv, 30 digits, outward rounding).  Rectangle endpoints are taken as the exact binary
# values of the stored floats.  Rows whose top edge is the float WMAX (which lies 9.3e-17 BELOW
# the true (1-phis)/2) are widened to an upper edge >= the true WMAX, so the tiling covers the
# whole admissible range 0 < w < (1-phis)/2.
import mpmath as mp, pickle, sys
from multiprocessing import Pool
iv=mp.iv; iv.dps=30
b,k=iv.mpf('0.99'),iv.mpf('0.1'); bb=1+b+k; ds=iv.sqrt(bb**2-4*b); PHS=(bb-ds)/(2*b); PHU=(bb+ds)/(2*b)
WTRUE=(1-PHS)/2
from fv import WMAX as _W; FWMAX=float(_W)   # the float WMAX used by the tables (fv.WMAX)
WUP=mp.mpf(WTRUE.b)+mp.mpf('1e-25')       # >= true WMAX
lo=lambda z: mp.mpf(z.a); hi=lambda z: mp.mpf(z.b)
def G(th,w): A=1-w; D=A-PHS; return w*PHS/(1-PHS)+iv.log(A*(1-PHS)/D)/(-iv.log(1-th))
al=lambda n,th,w:(1-w)*(1-(1-th)**(n+1))
def B4lo(N,ta,tb,wb):
    A=1-wb;D=A-PHS;q=1-ta
    s=max(hi(q**(N+1)*A/D), hi(q**(N+1)/(1-PHS-wb*tb)))
    if s>=1: return -mp.inf
    s=iv.mpf(s); tot=iv.mpf(0); S=iv.mpf(0); sj=iv.mpf(1); x=wb; j=0
    while True:
        T=D/(D+x)-S; tot+=(1-s)*sj*T
        S+=x*PHS/((A+x)*(D+x)); x*=q; sj*=s; j+=1
        if hi(sj)<mp.mpf(10)**-25 or j>8000: break
    Tinf=1-S-x*PHS/(A*D*ta)                 # lower bound for every later T_j
    return lo(tot)+(hi(sj)*min(lo(Tinf),0))
def lnP_lo(th,w):
    A=1-w;D=A-PHS;q=1-th; s=iv.mpf(0); x=w
    for i in range(6000):
        s+=iv.log(1+x/D)-iv.log(1+x/A); x*=q
        if hi(x)<mp.mpf(10)**-28: break
    return lo(-s-x*PHS/(A*D*th))
def mbar_hi(N,ta,tb,wa,wb):
    L=[];H=[]; cl=iv.mpf(1);ch=iv.mpf(1); pl=iv.mpf(1);ph=iv.mpf(1)
    for n in range(N):
        dmin=PHS-al(n,tb,wa); dmax=PHS-al(n,ta,wb)
        if lo(dmin)<=0: return mp.inf
        cl/=dmax; ch/=dmin
        amin=al(n,ta,wb); amax=al(n,tb,wa)
        ph*=(PHS-amin)/(PHU-amin); pl*=(PHS-amax)/(PHU-amax)
        L.append(lo(cl*(1-ph))); H.append(hi(ch*(1-pl)))
        cl*=wa*(1-(1-ta)**(n+1)); ch*=wb*(1-(1-tb)**(n+1))
    assert min(L)>=0 and min(H)>0
    best=-mp.inf
    for c in range(N+1):
        wts=[iv.mpf(L[n] if n<c else H[n]) for n in range(N)]
        best=max(best,hi(sum(n*wts[n] for n in range(N))/sum(wts)))
    return best
def check(args):
    N,ta,tb,wa,wb,r=args
    if wb==FWMAX: wb=WUP
    ta,tb,wa,wb=[iv.mpf(mp.mpf(v)) for v in (ta,tb,wa,wb)]
    if r=='empty': return r, (hi(al(N,tb,wa))<lo(PHS)) or (lo(al(N-1,ta,wb))>=hi(PHS)), None
    Gm=G(ta,wb)
    if r=='H': return r, hi(Gm)<=1, 1-hi(Gm)
    if r=='M':
        m=N-1+max(lo(1-Gm),B4lo(N,ta,tb,wb))-mbar_hi(N,ta,tb,wa,wb); return r, m>0, m
    if r=='T4':
        A=1-wb;D=A-PHS; gapmin=al(N,ta,wb)-PHS; lowmax=PHS-al(N-1,ta,wb)
        if lo(gapmin)<=0: return r, False, None
        lhs=hi(lowmax*wb*PHS/(A*D*ta*gapmin)); P1=lo(iv.exp(iv.mpf(lnP_lo(ta,wb))))
        return r, lhs<P1, P1/lhs-1
    return r, False, None
if __name__=='__main__':
    res=pickle.load(open(sys.argv[1],'rb')); Ns=[int(a) for a in sys.argv[2:]] or sorted(res)
    with Pool(4) as pool:
        for N in Ns:
            rows=[(N,ta,tb,wa,wb,r) for ta,tb,wa,wb,r,m in res[N]]
            out=pool.map(check,rows,chunksize=8)
            bad=[(rw,o) for rw,o in zip(rows,out) if not o[1]]
            ms=[o[2] for o in out if o[2] is not None]
            top=sum(1 for rw in rows if rw[4]==FWMAX)
            print('N*',N,'rows',len(rows),'nonempty',len(ms),'top rows widened',top,'FAILED',len(bad),
                  'smallest certified margin',mp.nstr(min(ms),4) if ms else '-',flush=True)
            for rw,o in bad[:5]: print('  fail',rw,o,flush=True)

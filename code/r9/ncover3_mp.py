# 30-digit re-check of every row of the round-12 corner tables (same formulas as ncover3.test)
import mpmath as mp, pickle, sys
mp.mp.dps=30
b,k=mp.mpf('0.99'),mp.mpf('0.1'); bb=1+b+k; ds=mp.sqrt(bb**2-4*b); PHS=(bb-ds)/(2*b); PHU=(bb+ds)/(2*b)
WMAX=(1-PHS)/2
G=lambda th,w: w*PHS/(1-PHS)+mp.log((1-w)*(1-PHS)/(1-w-PHS))/(-mp.log(1-th))
al=lambda n,th,w:(1-w)*(1-(1-th)**(n+1))
def B4(N,ta,tb,wb):
    A=1-wb;D=A-PHS;q=1-ta
    s=max(q**(N+1)*A/D, q**(N+1)/(1-PHS-wb*tb))
    if s>=1: return -mp.inf
    tot=mp.mpf(0); S=mp.mpf(0); sj=mp.mpf(1); j=0; x=wb
    while True:
        T=D/(D+x)-S; tot+=(1-s)*sj*T
        S+=x*PHS/((A+x)*(D+x)); x*=q; sj*=s; j+=1
        if sj<mp.mpf(10)**-25 or j>6000: break
    # tail: remaining weight sj times T_inf lower bound
    Tinf=1-S-x*PHS/(A*D*ta)
    return tot+sj*min(Tinf,0) if Tinf<0 else tot   # T_j >= T_inf; if T_inf>=0 drop (weights positive)
def lnP_lo(th,w):
    A=1-w;D=A-PHS;q=1-th; s=mp.mpf(0); x=w
    for i in range(4000):
        s+=mp.log1p(x/D)-mp.log1p(x/A); x*=q
        if x<mp.mpf(10)**-28: break
    return -s-x*PHS/(A*D*th)
def mbar_up(N,ta,tb,wa,wb):
    lo=[];hi=[]; cl=mp.mpf(1);ch=mp.mpf(1); pl=mp.mpf(1);ph=mp.mpf(1)
    for n in range(N):
        dmin=PHS-al(n,tb,wa); dmax=PHS-al(n,ta,wb)
        if dmin<=0: return mp.inf
        cl/=dmax; ch/=dmin
        amin=al(n,ta,wb); amax=al(n,tb,wa)
        ph*=(PHS-amin)/(PHU-amin); pl*=(PHS-amax)/(PHU-amax)
        lo.append(cl*(1-ph)); hi.append(ch*(1-pl))
        cl*=wa*(1-(1-ta)**(n+1)); ch*=wb*(1-(1-tb)**(n+1))
    best=-mp.inf
    for c in range(N+1):
        wts=[lo[n] if n<c else hi[n] for n in range(N)]
        best=max(best,sum(n*wts[n] for n in range(N))/sum(wts))
    return best
def check(N,ta,tb,wa,wb,r):
    if r=='empty': return al(N,tb,wa)<PHS or al(N-1,ta,wb)>=PHS, 0
    Gm=G(ta,wb)
    if r=='H': return Gm<=1, 1-Gm
    if r=='M':
        m=N-1+max(1-Gm,B4(N,ta,tb,wb))-mbar_up(N,ta,tb,wa,wb); return m>0, m
    if r=='T4':
        A=1-wb;D=A-PHS; gapmin=al(N,ta,wb)-PHS; lowmax=PHS-al(N-1,ta,wb)
        lhs=lowmax*wb*PHS/(A*D*ta*gapmin); P1=mp.exp(lnP_lo(ta,wb)); return gapmin>0 and lhs<P1, P1/lhs-1
    return False,0
# usage: python3 ncover3_mp.py TABLE.pkl [N ...]   (optional list of N*; default all N* in the table)
res=pickle.load(open(sys.argv[1],'rb')); Ns=[int(a) for a in sys.argv[2:]] or sorted(res)
for N in Ns:
    worst=mp.inf; nrow=0
    for ta,tb,wa,wb,r,m in res[N]:
        ok,mm=check(N,*[mp.mpf(repr(float(v))) for v in (ta,tb,wa,wb)],r)
        assert ok,(N,ta,tb,wa,wb,r)
        if r!='empty': nrow+=1; worst=min(worst,mm)
    print('N*',N,'rows',nrow,'all pass at 30 digits; smallest margin',mp.nstr(worst,4),flush=True)

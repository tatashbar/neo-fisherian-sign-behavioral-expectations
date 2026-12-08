import os
# Interval-arithmetic certificate of single crossing on boxes in (theta, w).
# For each box and each candidate N* in it, one of four exact tests must hold on the whole box:
#  T1 Lemma L:   gap*Rmin > K                        (no zero)
#  T2 Prop U:    N - I(w)/u - f(w) - w/(D+w) - a'(1)/Rmin > 0   (at most one zero, transversal)
#  T3 Lemma X:   low*Rmin > K^- * (gamma_{N-1}/gap - 1)^+        (no zero; N>=2)
#  T4 Lemma E:   P(1) > low * w*phis/(A*D*theta*gap)             (no zero; N>=2)
#  T34: thresholds of T3 and T4 overlap, so every low>0 in the box is covered (handles boxes straddling a lower edge)
import numpy as np
up=lambda x: np.nextafter(x, np.inf); dn=lambda x: np.nextafter(x,-np.inf)
def up3(x): return up(up(up(x)))
def dn3(x): return dn(dn(dn(x)))
class I:
    __slots__=('lo','hi')
    def __init__(s,lo,hi=None):
        s.lo=np.asarray(lo,float); s.hi=np.asarray(lo if hi is None else hi,float)
    def __add__(s,o):
        o=o if isinstance(o,I) else I(o); return I(dn(s.lo+o.lo),up(s.hi+o.hi))
    __radd__=__add__
    def __neg__(s): return I(-s.hi,-s.lo)
    def __sub__(s,o):
        o=o if isinstance(o,I) else I(o); return I(dn(s.lo-o.hi),up(s.hi-o.lo))
    def __rsub__(s,o): return I(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o)
        c=np.stack([s.lo*o.lo,s.lo*o.hi,s.hi*o.lo,s.hi*o.hi])
        lo=c.min(0); hi=c.max(0)
        lo=np.where(np.isnan(lo),-np.inf,lo); hi=np.where(np.isnan(hi),np.inf,hi)  # 0*inf: widen, never NaN
        return I(dn(lo),up(hi))
    __rmul__=__mul__
    def inv(s):
        bad=(s.lo<=0)&(s.hi>=0)
        lo=np.where(bad,-np.inf,dn(1/s.hi)); hi=np.where(bad,np.inf,up(1/s.lo))
        return I(lo,hi)
    def __truediv__(s,o):
        o=o if isinstance(o,I) else I(o); return s*o.inv()
    def __rtruediv__(s,o): return I(o)*s.inv()
    def log(s):
        with np.errstate(all='ignore'):
            lo=np.where(s.lo>0,dn3(np.log(np.maximum(s.lo,1e-300))),-np.inf)
            hi=np.where(s.hi>0,up3(np.log(np.maximum(s.hi,1e-300))),-np.inf)
        return I(lo,hi)
    def exp(s): return I(np.maximum(dn3(np.exp(s.lo)),0),up3(np.exp(s.hi)))
    def pos(s): return I(np.maximum(s.lo,0),np.maximum(s.hi,0))
def ipow(x,n):  # x>=0 interval, integer n>=0
    r=I(np.ones_like(x.lo))
    for _ in range(n): r=r*x
    return r
# constants as tight intervals (computed in high precision)
import mpmath as mp
mp.mp.dps=40
bb=1+mp.mpf('0.99')+mp.mpf('0.1'); dsc=mp.sqrt(bb**2-4*mp.mpf('0.99'))
_s=(bb-dsc)/(2*mp.mpf('0.99')); _u=(bb+dsc)/(2*mp.mpf('0.99'))
PHS=I(dn(float(_s)),up(float(_s))); PHU=I(dn(float(_u)),up(float(_u)))
def certify(t1,t2,w1,w2,NMAX=80,MP=400):
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th; D=A-PHS
    u=-(q.log())   # -ln q
    al=[]; ga=[]
    for n in range(NMAX+2):
        # q^(n+1) from endpoint powers (q in [1-t2,1-t1]), widened by 4 ulps each side
        e=n+1
        qp=I(dn3(dn(np.power(q.lo,e))),up3(up(np.power(q.hi,e))))
        al.append(A*(1-qp)); ga.append(w*(1-qp))
    # candidate N*: N with alpha_{N-1}<phis<alpha_N possible
    Nlo=np.zeros(len(t1),int); Nhi=np.zeros(len(t1),int)
    for n in range(NMAX+1):
        Nlo+= (al[n].hi<PHS.lo)      # surely below
        Nhi+= (al[n].lo<PHS.hi)      # possibly below
    a0=al[0]; g0=ga[0]
    Rmin=(PHU-PHS-(PHS-a0)*g0/(PHU-A-w))/((PHS-a0)*(PHU-a0))
    # P(1) lower bound: ln P = -sum_i ln((1+x/D)/(1+x/A)), x=w q^i ; tail beyond MP bounded by x_MP*phis/(A D theta)
    lnP=I(np.zeros_like(t1))
    for i in range(MP):
        qi=I(dn3(dn(np.power(q.lo,i))),up3(up(np.power(q.hi,i))))
        x=w*qi
        # ln((1+x/D)/(1+x/A)) is increasing in x: evaluate with interval x
        lnP=lnP-((1+x/D).log()-(1+x/A).log())
    qM=I(dn3(dn(np.power(q.lo,MP))),up3(up(np.power(q.hi,MP))))
    lnP=lnP-(w*qM*PHS/(A*D*th))
    P1lo=dn3(np.exp(lnP.lo))
    Iw=((A*(D+w))/(D*(A+w))).log(); fw=PHS*w/((A+w)*(D+w)); hw=w/(D+w)
    ok=np.zeros(len(t1),bool)
    okN={}
    for N in np.unique(np.concatenate([Nlo,Nhi])):
        if N<1 or N>NMAX: continue
        sel=(Nlo<=N)&(N<=Nhi)
        # products
        K=I(np.ones_like(t1)); ap=I(np.zeros_like(t1)); Km=None
        for m in range(N):
            dm=PHS-al[m]
            am=K/dm
            ap=ap+m*am
            if m==N-1: Km=K
            K=K*ga[m]/dm
        low=PHS-al[N-1]; gap=al[N]-PHS
        t1ok=(gap*Rmin).lo>K.hi
        t2ok=(N-Iw/u-fw-hw-ap/Rmin).lo>0
        if N>=2:
            t3ok=(low*Rmin).lo>(Km*(ga[N-1]/gap-1).pos()).hi
            t4ok=(up3(low.hi*(w*PHS/(A*D*th*gap)).hi) < P1lo) & (gap.lo>0)
            # T34: on the points of the box with N*=N we have low>0; T4 covers low below thr4, T3 covers low above thr3
            thr4=dn3(P1lo/(w*PHS/(A*D*th*gap)).hi)
            thr3=(Km*(ga[N-1]/gap-1).pos()/Rmin).hi
            t34ok=(thr4>thr3)&(gap.lo>0)
            t3ok=t3ok|t34ok
        else:
            t3ok=np.zeros(len(t1),bool); t4ok=t3ok
        if os.environ.get('NOT2')=='1': t2ok=np.zeros(len(t1),bool)
        good=t1ok|t2ok|t3ok|t4ok
        # mark failures only for boxes where N is a candidate
        okN[N]=(sel,good)
    ok=np.ones(len(t1),bool)
    for N,(sel,good) in okN.items(): ok&= ~sel | good
    ok&=(Nhi-Nlo)<=2
    ok&=(Nhi<NMAX)
    return ok,Nlo,Nhi
WMAX=float(up3(np.float64(float((1-_s)/2))))
def run(th0,th1,nth,nw,wmin=0.0,wmax=WMAX,maxdepth=14):
    T=np.linspace(th0,th1,nth+1); W=np.linspace(wmin,wmax,nw+1)
    t1,w1=np.meshgrid(T[:-1],W[:-1],indexing='ij'); t2,w2=np.meshgrid(T[1:],W[1:],indexing='ij')
    boxes=np.stack([t1.ravel(),t2.ravel(),w1.ravel(),w2.ravel()],1)
    nproved=0; area=0.; fails=[]
    for d in range(maxdepth+1):
        if len(boxes)==0: break
        ok,_,_=certify(boxes[:,0],boxes[:,1],boxes[:,2],boxes[:,3])
        nproved+=ok.sum(); area+=((boxes[ok,1]-boxes[ok,0])*(boxes[ok,3]-boxes[ok,2])).sum()
        bad=boxes[~ok]
        print('depth',d,'boxes',len(boxes),'certified',ok.sum(),'remaining',len(bad),flush=True)
        if d==maxdepth: fails=bad; break
        tm=(bad[:,0]+bad[:,1])/2; wm=(bad[:,2]+bad[:,3])/2
        boxes=np.concatenate([np.stack([bad[:,0],tm,bad[:,2],wm],1),np.stack([tm,bad[:,1],bad[:,2],wm],1),
                              np.stack([bad[:,0],tm,wm,bad[:,3]],1),np.stack([tm,bad[:,1],wm,bad[:,3]],1)])
    tot=(th1-th0)*(wmax-wmin)
    print('certified area fraction %.8f'%(area/tot))
    return fails
if __name__=='__main__':
    import sys
    a,b,n1,n2,md=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
    f=run(a,b,n1,n2,maxdepth=md)
    if len(f):
        print('uncertified boxes:',len(f),' theta range %.5f-%.5f'%(f[:,0].min(),f[:,1].max()),' w range %.5f-%.5f'%(f[:,2].min(),f[:,3].max()))
        np.save('r14b_fails_%s_%s.npy'%(a,b),f)

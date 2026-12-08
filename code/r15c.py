# Direct certificate: on (theta,w,N)-boxes, enclose F and F' on rho-boxes with interval forward-mode AD.
# A box is certified if every rho-box in [0,1] has F>0 or F'<0 (then F has at most one zero, a down-crossing).
import numpy as np, sys
from r15a import I, up3, dn3, PHS, PHU, certify as Tcert, WMAX
class AD:
    __slots__=('v','d')
    def __init__(s,v,d): s.v=v; s.d=d
    def __add__(s,o):
        if isinstance(o,AD): return AD(s.v+o.v,s.d+o.d)
        return AD(s.v+o,s.d)
    __radd__=__add__
    def __neg__(s): return AD(-s.v,-s.d)
    def __sub__(s,o):
        if isinstance(o,AD): return AD(s.v-o.v,s.d-o.d)
        return AD(s.v-o,s.d)
    def __rsub__(s,o): return AD(o-s.v,-s.d)
    def __rmul2__(s,o): return s*o
    def __mul__(s,o):
        if isinstance(o,AD): return AD(s.v*o.v,s.d*o.v+s.v*o.d)
        return AD(s.v*o,s.d*o)
    __rmul__=__mul__
    def __truediv__(s,o):
        if isinstance(o,AD):
            iv=o.v.inv(); val=s.v*iv
            return AD(val,(s.d-val*o.d)*iv)
        iv=(o if isinstance(o,I) else I(o)).inv(); return AD(s.v*iv,s.d*iv)
    def __rtruediv__(s,o):
        ov=o if isinstance(o,I) else I(np.zeros_like(s.v.lo)+o)
        return AD(ov,I(np.zeros_like(s.v.lo)))/s
# let I defer to AD when the other operand is AD
for _nm in ('__add__','__radd__','__sub__','__rsub__','__mul__','__rmul__','__truediv__','__rtruediv__'):
    _f=getattr(I,_nm)
    def _wrap(f):
        def g(s,o):
            if isinstance(o,AD): return NotImplemented
            return f(s,o)
        return g
    setattr(I,_nm,_wrap(_f))
def qpow(q,e):
    return I(dn3(dn3(np.power(q.lo,e))),up3(up3(np.power(q.hi,e))))
def Fenc(t1,t2,w1,w2,r1,r2,N,M=90,J=220):
    z=np.zeros_like(t1)
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th; D=A-PHS
    rho=AD(I(r1,r2),I(z+1))
    al=lambda n: A*(1-qpow(q,n+1)); ga=lambda n: w*(1-qpow(q,n+1))
    # g^u: tail enclosure at level M
    Gb=(1/(PHU-A-w*I(r2)))       # >= every g^u_n
    gu=AD(I(z,Gb.hi),I(z,(w*Gb*Gb).hi))
    for n in range(M-1,-1,-1):
        gu=(1+ga(n)*rho*gu)/(PHU-al(n))
    # h_{N+1}: positive series, c=q^{N+2}
    c=qpow(q,N+2)
    x0=w*rho*1.0
    T=AD(I(z+1),I(z))/(D+x0); S=T
    xj=x0
    for j in range(J):
        xn=w*qpow(q,j+1)*rho
        T=T*(c*(A+xj))/(D+xn); S=S+T; xj=xn
    r=(c*(A+w*qpow(q,J))/D).hi
    tail=np.where(r<1, T.v.hi*r/(1-r), np.inf)
    dt=(w/(D*th)).hi*tail
    S=AD(S.v+I(z,tail),S.d+I(-dt,z))
    hN=(1-ga(N+1)*rho*S)/(al(N+1)-PHS) if False else None
    # note: h_N = (1 - gamma_N rho h_{N+1})/(alpha_N - phis)
    hN=(1-ga(N)*rho*S)/(al(N)-PHS)
    g=-hN
    for m in range(N-1,-1,-1):
        g=(1+ga(m)*rho*g)/(PHS-al(m))
    Fv=g-gu
    return Fv.v,Fv.d
def direct(t1,t2,w1,w2,N,nr=16,depth=9):
    nb=len(t1); ok=np.ones(nb,bool)
    # basic validity: alpha_{N-1}<phis<alpha_N on whole box
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th
    aN=A*(1-qpow(q,N+1)); aN1=A*(1-qpow(q,N)) if N>=1 else None
    valid=(aN.lo>PHS.hi)&((aN1.hi<PHS.lo) if N>=1 else True)
    ok&=valid
    idx=np.repeat(np.arange(nb),nr); R=np.linspace(0,1,nr+1)
    r1=np.tile(R[:-1],nb); r2=np.tile(R[1:],nb)
    keep=valid[idx]; idx,r1,r2=idx[keep],r1[keep],r2[keep]
    for d in range(depth+1):
        if len(idx)==0: break
        Fv,Fd=Fenc(t1[idx],t2[idx],w1[idx],w2[idx],r1,r2,N)
        good=(Fv.lo>0)|(Fd.hi<0)
        bad=~good
        if d==depth:
            ok[np.unique(idx[bad])]=False; break
        idx,r1,r2=idx[bad],r1[bad],r2[bad]
        m=(r1+r2)/2
        idx=np.concatenate([idx,idx]); r1,r2=np.concatenate([r1,m]),np.concatenate([m,r2])
    return ok
def certify2(t1,t2,w1,w2):
    okT,Nlo,Nhi=Tcert(t1,t2,w1,w2)
    ok=okT.copy()
    rest=np.where(~okT)[0]
    if len(rest)==0: return ok
    # for the rest: every candidate N must pass T (recomputed per N) or direct
    sub=rest
    good=np.ones(len(sub),bool)
    for N in range(int(Nlo[sub].min()),int(Nhi[sub].max())+1):
        cand=(Nlo[sub]<=N)&(N<=Nhi[sub])
        if not cand.any(): continue
        ii=sub[cand]
        dk=direct(t1[ii],t2[ii],w1[ii],w2[ii],N)
        # T-tests per N are not separated in Tcert; direct must hold for every candidate unless the box passes T as a whole
        g=good[cand]; g&=dk; good[cand]=g
    ok[sub]=good
    return ok
def run(th0,th1,nth,nw,maxdepth):
    T=np.linspace(th0,th1,nth+1); W=np.linspace(0.0,WMAX,nw+1)
    t1,w1=np.meshgrid(T[:-1],W[:-1],indexing='ij'); t2,w2=np.meshgrid(T[1:],W[1:],indexing='ij')
    boxes=np.stack([t1.ravel(),t2.ravel(),w1.ravel(),w2.ravel()],1); area=0.; tot=(th1-th0)*WMAX
    for d in range(maxdepth+1):
        if len(boxes)==0: break
        ok=certify3(*boxes.T)
        area+=((boxes[ok,1]-boxes[ok,0])*(boxes[ok,3]-boxes[ok,2])).sum()
        bad=boxes[~ok]
        print('depth',d,'boxes',len(boxes),'certified',ok.sum(),'remaining',len(bad),'area %.8f'%(area/tot),flush=True)
        if d==maxdepth: break
        tm=(bad[:,0]+bad[:,1])/2; wm=(bad[:,2]+bad[:,3])/2
        boxes=np.concatenate([np.stack([bad[:,0],tm,bad[:,2],wm],1),np.stack([tm,bad[:,1],bad[:,2],wm],1),
                              np.stack([bad[:,0],tm,wm,bad[:,3]],1),np.stack([tm,bad[:,1],wm,bad[:,3]],1)])
    if len(bad): np.save('r15c_fail_%s_%s.npy'%(th0,th1),bad); print('left: theta %.4f-%.4f w %.4f-%.4f'%(bad[:,0].min(),bad[:,1].max(),bad[:,2].min(),bad[:,3].max()))
    return bad

# ---------- edge test: one formula on both sides of the knife edge alpha_N = phis ----------
# F = R - K rho^N nu / delta, delta = alpha_N - phis, R = a - g^u (a truncated below N), nu = 1 - gamma_N rho h_{N+1}.
# Upper side (delta>0, N*=N): at each rho, X = K rho^N nu/R < Y = K (rho^N nu)'/R' (R,R'>0) => F>0 or F'<0.
# Lower side (delta<0, N*=N+1): F = R + K rho^N nu/|delta| > 0 if R>0 and nu>=0.
def edge_enc(t1,t2,w1,w2,r1,r2,N,M=90,J=220):
    z=np.zeros_like(t1)
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th; D=A-PHS
    rho=AD(I(r1,r2),I(z+1))
    al=lambda n: A*(1-qpow(q,n+1)); ga=lambda n: w*(1-qpow(q,n+1))
    Gb=(1/(PHU-A-w*I(r2)))
    gu=AD(I(z,Gb.hi),I(z,(w*Gb*Gb).hi))
    for n in range(M-1,-1,-1): gu=(1+ga(n)*rho*gu)/(PHU-al(n))
    c=qpow(q,N+2); x0=w*rho*1.0
    T=AD(I(z+1),I(z))/(D+x0); S=T; xj=x0
    for j in range(J):
        xn=w*qpow(q,j+1)*rho; T=T*(c*(A+xj))/(D+xn); S=S+T; xj=xn
    r=(c*(A+w*qpow(q,J))/D).hi
    tail=np.where(r<1, T.v.hi*r/(1-r), np.inf); dt=(w/(D*th)).hi*tail
    S=AD(S.v+I(z,tail),S.d+I(-dt,z))
    nu=1-ga(N)*rho*S
    a=AD(I(z),I(z))
    for m in range(N-1,-1,-1): a=(1+ga(m)*rho*a)/(PHS-al(m))
    R=a-gu
    K=I(z+1)
    for m in range(N): K=K*ga(m)/(PHS-al(m))
    rN=AD(I(z+1),I(z))
    for _ in range(N): rN=rN*rho
    Pn=rN*nu
    return R,K,Pn,nu
def edge(t1,t2,w1,w2,N,nr=16,depth=9,need_up=True,need_lo=True):
    nb=len(t1); ok=np.ones(nb,bool)
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th
    valid=(A*(1-qpow(q,N+2))).lo>PHS.hi
    if N>=1: valid&=(A*(1-qpow(q,N))).hi<PHS.lo
    ok&=valid
    idx=np.repeat(np.arange(nb),nr); R_=np.linspace(0,1,nr+1)
    r1=np.tile(R_[:-1],nb); r2=np.tile(R_[1:],nb)
    keep=valid[idx]; idx,r1,r2=idx[keep],r1[keep],r2[keep]
    for d in range(depth+1):
        if len(idx)==0: break
        R,K,Pn,nu=edge_enc(t1[idx],t2[idx],w1[idx],w2[idx],r1,r2,N)
        # upper side
        Kp=K*Pn.v
        up_ok=((Kp.hi<=0)&(R.v.lo>0))|((R.v.lo>0)&(R.d.lo>0)&(((K*Pn.v)/R.v).hi<((K*Pn.d)/R.d).lo))|((R.d.hi<=0)&((K*Pn.d).lo>0))
        rho=I(r1,r2)
        # elasticity form: at any zero, F'=(R/rho)(e_R - N - e_nu); avoids 0/0 at rho=0
        el=(R.v.lo>0)&(nu.v.lo>0)&(((rho*R.d)/R.v).hi<(N+((rho*nu.d)/nu.v)).lo)
        up_ok=up_ok|el
        lo_ok=(R.v.lo>0)&(nu.v.lo>=0)
        good=(up_ok|(not need_up))&(lo_ok|(not need_lo))
        bad=~good
        if d==depth: ok[np.unique(idx[bad])]=False; break
        idx,r1,r2=idx[bad],r1[bad],r2[bad]; m=(r1+r2)/2
        idx=np.concatenate([idx,idx]); r1,r2=np.concatenate([r1,m]),np.concatenate([m,r2])
    return ok
def certify3(t1,t2,w1,w2):
    okT,Nlo,Nhi=Tcert(t1,t2,w1,w2)
    ok=okT.copy(); rest=np.where(~okT)[0]
    if len(rest)==0: return ok
    good=np.zeros(len(rest),bool)
    one=Nhi[rest]==Nlo[rest]; two=Nhi[rest]==Nlo[rest]+1
    for N in np.unique(Nlo[rest]):
        s1=one&(Nlo[rest]==N)
        if s1.any():
            ii=rest[s1]; g1=direct(t1[ii],t2[ii],w1[ii],w2[ii],int(N))
            # near a knife edge but on one side: same-formula edge test, one side only
            jj=~g1
            if jj.any():
                g1[jj]=edge(t1[ii[jj]],t2[ii[jj]],w1[ii[jj]],w2[ii[jj]],int(N),need_lo=False)
            jj=~g1
            if jj.any() and N>=1:
                g1[jj]=edge(t1[ii[jj]],t2[ii[jj]],w1[ii[jj]],w2[ii[jj]],int(N)-1,need_up=False)
            good[s1]=g1
        s2=two&(Nlo[rest]==N)
        if s2.any():
            ii=rest[s2]; good[s2]=edge(t1[ii],t2[ii],w1[ii],w2[ii],int(N))
    ok[rest]=good
    return ok

if __name__=='__main__':
    run(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))

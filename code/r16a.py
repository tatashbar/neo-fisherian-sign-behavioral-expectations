# Round 8: Lemma Gamma' (closed-form) + hand lemmas T1-T4: how much of the window do they settle without rho-boxes?
import numpy as np, inspect, sys
import r15a
from r15a import I, PHS, WMAX, dn, up
src=inspect.getsource(r15a.certify).replace('return ok,Nlo,Nhi','return ok,Nlo,Nhi,okN,al,ga')
ns=dict(vars(r15a)); exec(src,ns); certifyN=ns['certify']
def gamma_ok(al,ga,N):
    # x(rho) = gamma_N rho h_{N+1}(rho) <= gamma_N rho (1 - b rho)/(alpha_{N+1}-phis),
    # b = gamma_{N+1} * l2,  l2 = max(0,(1 - gamma_{N+2}/(alpha_{N+3}-phis))/(alpha_{N+2}-phis)) <= h_{N+2}(1) <= h_{N+2}(rho)
    d1=al[N+1]-PHS; d2=al[N+2]-PHS; d3=al[N+3]-PHS
    l2=(1-ga[N+2]/d3)/d2; l2lo=np.maximum(l2.lo,0)
    b=dn(ga[N+1].lo*l2lo)                     # lower bound of b (smaller b = larger sup)
    S=np.where(b<=0.5, up(1-b), up(1/np.maximum(4*b,1e-300)))   # sup_{[0,1]} rho(1-b rho)
    xs=(ga[N]/d1).hi*S
    return (up(xs)<=0.5)&(d1.lo>0)&(d3.lo>0)
def hand(t1,t2,w1,w2):
    ok,Nlo,Nhi,okN,al,ga=certifyN(t1,t2,w1,w2)
    okH=np.ones(len(t1),bool); okG=np.ones(len(t1),bool)
    for N in range(max(1,Nlo.min()),Nhi.max()+1):
        sel=(Nlo<=N)&(N<=Nhi)
        gT=okN[N][1] if N in okN else np.zeros(len(t1),bool)
        gG=gamma_ok(al,ga,N)
        if N==1: gT=np.ones(len(t1),bool)   # Corollary S1: N*=1 has at most one zero (proved by hand)
        okH&=~sel|gT|gG; okG&=~sel|gG
    okH&=(Nhi<80); okH&=(Nhi-Nlo)<=2
    return ok,okH,okG,Nlo,Nhi
def run(th0,th1,nth,nw,maxdepth):
    T=np.linspace(th0,th1,nth+1); W=np.linspace(0.0,WMAX,nw+1)
    t1,w1=np.meshgrid(T[:-1],W[:-1],indexing='ij'); t2,w2=np.meshgrid(T[1:],W[1:],indexing='ij')
    boxes=np.stack([t1.ravel(),t2.ravel(),w1.ravel(),w2.ravel()],1); tot=(th1-th0)*WMAX
    aT=aH=aG=0.
    for d in range(maxdepth+1):
        okT,okH,okG,_,_=hand(*boxes.T)
        ar=(boxes[:,1]-boxes[:,0])*(boxes[:,3]-boxes[:,2])
        okTT=okH&~okG&okT
        aT+=ar[okT].sum(); aH+=ar[okH].sum(); aG+=ar[okG].sum()
        boxes=boxes[~okH]
        if d==maxdepth or len(boxes)==0: break
        tm=(boxes[:,0]+boxes[:,1])/2; wm=(boxes[:,2]+boxes[:,3])/2; b=boxes
        boxes=np.concatenate([np.stack([b[:,0],tm,b[:,2],wm],1),np.stack([tm,b[:,1],b[:,2],wm],1),
                              np.stack([b[:,0],tm,wm,b[:,3]],1),np.stack([tm,b[:,1],wm,b[:,3]],1)])
    print('theta %.4f-%.4f: T1-T4 alone %.4f | Gamma alone %.4f | union %.4f | left for rho-boxes %.4f'%(th0,th1,aT/tot,aG/tot,aH/tot,1-aH/tot),flush=True)
    return aH/tot
if __name__=='__main__':
    run(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))

# ---- Lemma Gamma'' : derivative recursion. P_n := 1 + e(h_n) = 1 - x_n P_{n+1}/(1 - x_n), x_n = gamma_n rho h_{n+1}.
# P_{N*} = e(rho h_{N*}) >= 0 on (0,1] gives (F) at every zero (Corollary F3).  Base at level M: P_M in [1 - w/(D theta), 1].
def gamma2_ok(t1,t2,w1,w2,N,nr=32,M=40):
    from r15c import qpow
    nb=len(t1); ok=np.ones(nb,bool)
    Rg=np.linspace(0,1,nr+1)
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th; D=A-PHS
    al=lambda n: A*(1-qpow(q,n+1)); ga=lambda n: w*(1-qpow(q,n+1))
    ok&=(al(N)-PHS).lo>0
    for i in range(nr):
        rho=I(np.full(nb,Rg[i]),np.full(nb,Rg[i+1]))
        h=I(np.zeros(nb),(1/(al(N+M+1)-PHS)).hi)          # h_{N+M+1} in [0, 1/(alpha-phis)]
        P=I(np.maximum(dn(1-(w/(D*th)).hi),-1e300),np.ones(nb))   # P_{N+M+1}
        P=I(np.minimum(P.lo,1),P.hi)
        for n in range(N+M,N-1,-1):
            x=ga(n)*rho*h
            good=x.hi<1
            ok&=good
            xs=I(np.where(good,x.lo,0),np.where(good,x.hi,0.5))
            P=1-(xs/(1-xs))*P
            h=(1-x)/(al(n)-PHS)
            h=I(np.maximum(h.lo,0),h.hi)                   # h>0 (positive series)
        ok&=P.lo>=0
    return ok

# ---- Lemma M (round 9): (F) on all of (0,1] from the slack N-1-mbar.
# On [ra,rb]: mbar(rho) <= mbar(rb) (mbar is increasing: d mbar/d ln rho = variance >= 0), and
# P_N = e(rho h_N) is enclosed by the derivative recursion. Test: P_N.lo > mbar(rb) - (N-1).
def mbar_hi(t1,t2,w1,w2,N,rb):
    from r15c import qpow
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th
    al=lambda n: A*(1-qpow(q,n+1)); ga=lambda n: w*(1-qpow(q,n+1))
    cs=I(np.ones_like(t1)); cu=I(np.ones_like(t1)); num=I(np.zeros_like(t1)); den=I(np.zeros_like(t1))
    rp=I(np.ones_like(t1)); r=I(rb,rb)
    for k in range(N):
        cs=cs/(PHS-al(k)); cu=cu/(r15a.PHU-al(k)); d=cs-cu
        num=num+k*d*rp; den=den+d*rp
        cs=cs*ga(k); cu=cu*ga(k); rp=rp*r
    # mbar = num/den with d_n>0: bound by a ratio of positive sums, each enclosed
    return (num/den).hi
def lemmaM_ok(t1,t2,w1,w2,N,nr=32,M=60):
    from r15c import qpow
    nb=len(t1); ok=np.ones(nb,bool)
    Rg=np.linspace(0,1,nr+1)
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th; D=A-PHS
    al=lambda n: A*(1-qpow(q,n+1)); ga=lambda n: w*(1-qpow(q,n+1))
    ok&=(al(N)-PHS).lo>0
    if N>=1: ok&=(al(N-1)-PHS).hi<0
    for i in range(nr):
        rho=I(np.full(nb,Rg[i]),np.full(nb,Rg[i+1]))
        h=I(np.zeros(nb),(1/(al(N+M+1)-PHS)).hi)
        P=I(np.maximum(dn(1-(w/(D*th)).hi),-1e300),np.ones(nb))
        for n in range(N+M,N-1,-1):
            x=ga(n)*rho*h
            good=x.hi<1; ok&=good
            xs=I(np.where(good,x.lo,0),np.where(good,x.hi,0.5))
            P=1-(xs/(1-xs))*P
            h=(1-x)/(al(n)-PHS); h=I(np.maximum(h.lo,0),h.hi)
        mb=mbar_hi(t1,t2,w1,w2,N,np.full(nb,Rg[i+1]))
        ok&=(P.lo+(N-1))>mb
    return ok

# Sharper base for the derivative recursion (round 9): at a deep level L the series h_L = sum_j a^j B_j,
# a = q^{L+1} A/D, B_0 = 1/(D+x0), x0 = w rho, gives h_L in [1/(D+x0), 1/(D - q^{L+1}A)] and
# P_L = 1+e(h_L) in [D/(D+x0) - s1*Emax, 1 - (1-s1) x0/(D+x0)], s1 = a/(1-a)*(D+x0)/D, Emax = x0 phis/(A D theta) + x0/(D+x0).
def base_L(th,w,A,D,q,rho,L):
    from r15c import qpow
    cA=qpow(q,L+1)*A; a=cA/D
    x0=w*rho
    h=I((1/(D+x0)).lo,(1/(D+x0)+(a/(1-a))/D).hi)   # B_0 + sum_{j>=1} a^j/D
    s1=(a/(1-a))*(D+x0)/D
    Em=x0*PHS/(A*D*th)+x0/(D+x0)
    P=I((D/(D+x0)-s1*Em).lo,(1-(1-s1)*x0/(D+x0)).hi)
    return h,P
def lemmaM2_ok(t1,t2,w1,w2,N,nr=32,M=20,whole_box=True):
    # whole_box=False: claim only for the points of the box with N*=N (levels >= N+1 above phis, levels < N below)
    from r15c import qpow
    nb=len(t1); ok=np.ones(nb,bool)
    Rg=np.linspace(0,1,nr+1)
    th=I(t1,t2); w=I(w1,w2); A=1-w; q=1-th; D=A-PHS
    al=lambda n: A*(1-qpow(q,n+1)); ga=lambda n: w*(1-qpow(q,n+1))
    if whole_box:
        ok&=(al(N)-PHS).lo>0
        if N>=1: ok&=(al(N-1)-PHS).hi<0
    else:
        ok&=(al(N+1)-PHS).lo>0          # levels >= N+1 above phis on the whole box
        if N>=2: ok&=(al(N-2)-PHS).hi<0  # levels <= N-2 below phis on the whole box
    for i in range(nr):
        rho=I(np.full(nb,Rg[i]),np.full(nb,Rg[i+1]))
        h,P=base_L(th,w,A,D,q,rho,N+M+1)
        ok&=(qpow(q,N+M+2)*A/D).hi<0.5
        for n in range(N+M,N-1,-1):
            x=ga(n)*rho*h
            good=x.hi<1; ok&=good
            xs=I(np.where(good,x.lo,0),np.where(good,x.hi,0.5))
            P=1-(xs/(1-xs))*P
            h=(1-x)/(al(n)-PHS); h=I(np.maximum(h.lo,0),h.hi)
        mb=mbar_hi(t1,t2,w1,w2,N,np.full(nb,Rg[i+1]))
        ok&=(P.lo+(N-1))>mb
    return ok

# ---- Lemma B (round 10): closed form at rho=1, no rho-boxes.
# P_N = e(rho h_N) = sum_j pi_j (1+e(B_j)) >= D/(D+w rho) - f(w rho) - I(w rho)/u   (each 1+e(B_j) >= that)
# Each term is monotone in rho (decreasing), and mbar is increasing, so N-1-mbar(rho)+bound is decreasing in rho:
# test at rho=1:  N - 1 - mbar(1) + D/(D+w) - f(w) - I(w)/u > 0  =>  Lemma M holds on (0,1].
def lemmaB_ok(t1,t2,w1,w2,N):
    th=I(t1,t2); w=I(w1,w2); A=1-w; D=A-PHS; q=1-th
    u=-(q.log())
    f=w*PHS/((A+w)*(D+w)); Iw=((A*(D+w))/(D*(A+w))).log()
    lowerP=D/(D+w)-f-Iw/u
    mb=mbar_hi(t1,t2,w1,w2,N,np.ones(len(t1)))
    ok=(lowerP.lo+(N-1))>mb
    ok&=(A*D-w*w).lo>0   # w<sqrt(AD): f(x) increasing on [0,w]
    return ok

# Lemma B2 (round 10): the series weights pi_j have ratios s_j = q^{N+1}(A+x_j)/(D+x_{j+1}) <= sb := max(s_0, a) < 1,
# so pi is stochastically below Geometric(sb) and E_pi[S_j] <= sum_i f(x_i) sb^{i+1}, S_j = sum_{i<j} f(x_i) increasing in j.
# P_N >= D/(D+x0) - [sum_{i<K} f(x_i) sb^{i+1} + (phis x0/(A D)) q^K sb^{K+1}/(1 - sb q)].  All pieces worsen as rho rises.
def lemmaB2_ok(t1,t2,w1,w2,N,K=8):
    from r15c import qpow
    th=I(t1,t2); w=I(w1,w2); A=1-w; D=A-PHS; q=1-th
    u=-(q.log())
    fw=w*PHS/((A+w)*(D+w)); Iw=((A*(D+w))/(D*(A+w))).log()
    lp1=(D/(D+w)-fw-Iw/u).lo
    qN=qpow(q,N+1)
    a=(qN*A/D).hi; s0=(qN*(A+w)/(D+w*q)).hi
    sb=np.maximum(a,s0); good=(sb<1)
    sbs=np.where(good,sb,0.5)
    S=np.zeros(len(t1))
    for i in range(K):
        x=w*qpow(q,i); f=(x*PHS/((A+x)*(D+x))).hi
        S=up(S+up(f*up(sbs**(i+1))))
    tail=((w*PHS/(A*D))*qpow(q,K)).hi*up(sbs**(K+1))/dn(1-sbs*q.hi)
    S=up(S+up(tail))
    lp2=np.where(good, dn((D/(D+w)).lo-S), -np.inf)
    lp=np.maximum(lp1,lp2)
    # Lemma B3: if T_j = D/(D+x_j) - S_j is decreasing in j, P_N >= T_inf = 1 - sum_i f(x_i)
    dec=((D*th*A).hi<=(PHS*D).lo)&((D*th*(A+w)).hi<=(PHS*(D+q*w)).lo)
    S3=np.zeros(len(t1))
    for i in range(3*K):
        x=w*qpow(q,i); S3=up(S3+(x*PHS/((A+x)*(D+x))).hi)
    S3=up(S3+((w*PHS/(A*D*th))*qpow(q,3*K)).hi)
    lp3=np.where(dec, dn(1-S3), -np.inf)
    lp=np.maximum(lp,lp3)
    mb=mbar_hi(t1,t2,w1,w2,N,np.ones(len(t1)))
    ok=(lp+(N-1))>mb
    ok&=(A*D-w*w).lo>0
    return ok

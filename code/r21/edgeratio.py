import mpmath as mp, edgemono as E
mp.mp.dps=60
PHS=E.PHS
def prod(N,w):
    A=1-w; D=A-PHS; q=(D/A)**(mp.mpf(1)/N); s=mp.mpf(0); x=w
    while x>mp.mpf(10)**-70: s+=mp.log1p(x/A)-mp.log1p(x/D); x*=q
    return mp.exp(s)
def J(w):
    A=1-w; D=A-PHS
    return mp.quad(lambda x: mp.log(A*(D+x)/(D*(A+x)))/x,[0,w])
for w in [E.WMAX*(1-mp.mpf(10)**-20), mp.mpf('0.08'), mp.mpf('0.03')]:
    print('w',float(w),'J',mp.nstr(J(w),6))
    for N in [2,4,8,12,24,48]:
        P,th=E.Pedge(N,w); Pi=prod(N,w); print('  N',N,'theta %.4f'%float(th),'P_edge',mp.nstr(P,6),'Prod',mp.nstr(Pi,6),'ratio',mp.nstr(P/Pi,8),flush=True)

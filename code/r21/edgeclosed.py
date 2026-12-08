import mpmath as mp, edgemono as E
mp.mp.dps=50; PHS=E.PHS
def PiS(N,w):
    A=1-w; D=A-PHS; q=(D/A)**(mp.mpf(1)/N); L=mp.mpf(0); S=mp.mpf(0); x=w
    while x>mp.mpf(10)**-60: L+=mp.log1p(x/A)-mp.log1p(x/D); S+=PHS*x/((A+x)*(D+x)); x*=q
    Pi=mp.exp(L); return Pi*S/(1-Pi)
for w in [E.WMAX*(1-mp.mpf(10)**-20), mp.mpf('0.08'), mp.mpf('0.03'), mp.mpf('0.001')]:
    for N in [2,3,7,12,30]:
        P,th=E.Pedge(N,w); C=PiS(N,w); print('w %.4f N %d  P_edge %s  closed %s  diff %s'%(float(w),N,mp.nstr(P,12),mp.nstr(C,12),mp.nstr(P-C,3)))

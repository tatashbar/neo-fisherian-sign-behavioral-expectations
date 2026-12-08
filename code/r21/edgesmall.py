import mpmath as mp, edgemono as E
mp.mp.dps=80
E.PHS=E.PHS; 
for w in [E.WMAX*(1-mp.mpf(10)**-20), mp.mpf('0.08'), mp.mpf('0.03')]:
    for N in [12,16,24,32,48,64]:
        P,th=E.Pedge(N,w); print('w %.4f N %d theta %.4f P_edge %s  theta*ln(P) %s'%(float(w),N,float(th),mp.nstr(P,6),mp.nstr(th*mp.log(P),5)),flush=True)

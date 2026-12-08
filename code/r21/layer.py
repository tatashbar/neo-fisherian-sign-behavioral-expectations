import mpmath as mp, cellmargin as C, edgemono as E
mp.mp.dps=60; PHS=C.PHS
for N in [8,12,16]:
  for w in [mp.mpf('0.07'),E.WMAX*(1-mp.mpf(10)**-12)]:
    A=1-w; D=A-PHS; out=[]
    for e in range(40,0,-3):
        low=mp.mpf(10)**-e
        th=1-(1-(PHS-low)/A)**(mp.mpf(1)/N)
        if (1-w)*(1-(1-th)**(N+1))<=PHS: continue
        m=N-1+C.P(N,th,w)-C.mbar(N,th,w); out.append((e,m))
    print('N',N,'w %.3f'%float(w),'P_edge',mp.nstr(E.Pedge(N,w)[0],4),' '.join('1e-%d:%s'%(e,mp.nstr(m,3)) for e,m in out),flush=True)

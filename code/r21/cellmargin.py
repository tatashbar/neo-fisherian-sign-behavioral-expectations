# exact margin N-1+P_N(1)-mbar(1) across a cell at fixed w (30 digits)
import mpmath as mp, edgemono as E
mp.mp.dps=30; PHS=E.PHS
b,k=mp.mpf('0.99'),mp.mpf('0.1'); bb=1+b+k; ds=mp.sqrt(bb**2-4*b); PHU=(bb+ds)/(2*b)
def P(N,th,w):
    A=1-w;D=A-PHS;q=1-th;a=q**(N+1)*A/D
    num=den=S=lnB=mp.mpf(0); x=w; j=0
    while True:
        wj=a**j*mp.exp(lnB)/(D+x); num+=wj*(D/(D+x)-S); den+=wj
        if wj<mp.mpf(10)**-30*den and j>10: break
        S+=PHS*x/((A+x)*(D+x)); lnB+=mp.log1p(x/A)-mp.log1p(x/D); x*=q; j+=1
    return num/den
def mbar(N,th,w):
    q=1-th; al=lambda n:(1-w)*(1-q**(n+1)); ga=lambda n:w*(1-q**(n+1))
    c=mp.mpf(1); pp=mp.mpf(1); num=den=mp.mpf(0)
    for n in range(N):
        c/=(PHS-al(n)); pp*=(PHS-al(n))/(PHU-al(n)); d=c*(1-pp); num+=n*d; den+=d; c*=ga(n)
    return num/den
def edges(N,w):
    A=1-w; return 1-(1-PHS/A)**(mp.mpf(1)/(N+1)), 1-(1-PHS/A)**(mp.mpf(1)/N)   # theta at upper edge (gap=0), lower edge (low=0)
for N in [3,8,12,16]:
    for w in [mp.mpf('0.02'),mp.mpf('0.07'),mp.mpf('0.12'),E.WMAX*(1-mp.mpf(10)**-12)]:
        tu,tl=edges(N,w); ms=[]
        for i in range(1,40):
            th=tu+(tl-tu)*mp.mpf(i)/40; ms.append(N-1+P(N,th,w)-mbar(N,th,w))
        inc=all(ms[i+1]<ms[i] for i in range(len(ms)-1))
        print('N',N,'w %.3f'%float(w),'margin from upper to lower edge: %s ... %s  min %s  decreasing in theta: %s'%(mp.nstr(ms[0],4),mp.nstr(ms[-1],4),mp.nstr(min(ms),4),inc),flush=True)

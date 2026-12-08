# Round 13: P_N(1) on the lower knife edge (alpha_{N-1} = phis) as a function of w, 30 digits.
import mpmath as mp; mp.mp.dps=30
b,k=mp.mpf('0.99'),mp.mpf('0.1'); bb=1+b+k; ds=mp.sqrt(bb**2-4*b); PHS=(bb-ds)/(2*b); WMAX=(1-PHS)/2
def Pedge(N,w):
    A=1-w; D=A-PHS; q=(D/A)**(mp.mpf(1)/N); a=q**(N+1)*A/D   # = q on the edge
    num=mp.mpf(0); den=mp.mpf(0); S=mp.mpf(0); lnB=mp.mpf(0); x=w; j=0
    while True:
        Bj=mp.exp(lnB)/(D+x); wj=a**j*Bj; T=D/(D+x)-S
        num+=wj*T; den+=wj
        if wj<mp.mpf(10)**-32*den and j>10: break
        S+=PHS*x/((A+x)*(D+x)); lnB+=mp.log1p(x/A)-mp.log1p(x/D); x*=q; j+=1
    return num/den, 1-q
if __name__=="__main__":
  for N in range(2,13):
     ws=[WMAX*mp.mpf(i)/400 for i in range(1,401)]
     vals=[Pedge(N,w)[0] for w in ws]
     dec=all(vals[i+1]<vals[i] for i in range(len(vals)-1))
     print(N,'P at w->0+: %s  at WMAX: %s  theta range %s-%s  strictly decreasing on grid: %s'%(mp.nstr(vals[0],4),mp.nstr(vals[-1],4),mp.nstr(Pedge(N,ws[0])[1],4),mp.nstr(Pedge(N,ws[-1])[1],4),dec),flush=True)

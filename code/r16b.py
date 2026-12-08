# Small-w tail for theta=0.03, w in (0, w0], w0=1e-12: margins with the ln(1/w) terms removed by hand.
import mpmath as mp
from mpmath import iv
mp.mp.dps=40; iv.dps=40
bb=1+mp.mpf('0.99')+mp.mpf('0.1'); dsc=mp.sqrt(bb**2-4*mp.mpf('0.99'))
phs=(bb-dsc)/(2*mp.mpf('0.99')); phu=(bb+dsc)/(2*mp.mpf('0.99'))
e=mp.mpf(10)**-35
PHS=iv.mpf([phs-e,phs+e]); PHU=iv.mpf([phu-e,phu+e])
L=-iv.log(1-PHS)
TH=mp.mpf('0.03'); th=iv.mpf(TH); w0=mp.mpf(10)**-12
W=iv.mpf([0,w0]); A=1-W; D=A-PHS
cA=lambda w:(1-w-phs)/(1-w)
ell_hi=-mp.log(cA(w0)); ell_lo=mp.mpf(L.a)
Q_lo=mp.pi**2/6-mp.polylog(2,1-phs)+mp.polylog(2,1-1/cA(w0))-e
J_hi=mp.polylog(2,-w0/(1-w0))-mp.polylog(2,-w0/(1-w0-phs))+e
I_hi=mp.log((1-w0)*(1-w0-phs+w0)/((1-w0-phs)*(1-w0+w0)))+e   # I(w)=ln[A(D+w)/(D(A+w))], increasing in w
G=1/(PHU-1); Rmin=(PHU-PHS-PHS*th*W*G)/(PHS*PHU)
# kappa >= ell ln(1/w) + kb, kb = ell*ln(phis) + Q  (ln phis<0, so use ell_hi)
kb=ell_hi*mp.log(phs)+Q_lo
# lK <= -(ell ln(1/w)+kb)(1-th)/th + 2 ln(1/w) + C1,  C1 = ln phis + 1 - ln th + th/(2(1-th)) + ln(th A^2/(phis - th A))
C1=mp.mpf((iv.log(PHS)+1-iv.log(th)+th/(2*(1-th))+iv.log(th*A*A/(PHS-th*A))).b)
# --- Case E/X: mE = ell(1-th)/th ln(1/w) + Bk, bracket:
Bk=(iv.mpf(kb*(1-TH)/TH) - J_hi/TH - I_hi + iv.log(A*D*D*th*th/(2*PHS)).a - iv.log(PHS).b - 1 + mp.log(TH) - TH/(2*(1-TH)) \
   - iv.log(th*A*A/(PHS-th*A)).b - iv.log(2/(th*D*Rmin)).b).a
coef=ell_lo*(1-TH)/TH
Bk=Bk.a if hasattr(Bk,'a') else Bk
lo=lambda z: mp.mpf(z.a.a) if hasattr(z,'a') and hasattr(z.a,'a') else (mp.mpf(z.a) if hasattr(z,'a') else mp.mpf(z))
coef=lo(coef); Bk=lo(Bk)
print('E/X: mE >= %.4f*ln(1/w) + (%.4f)  -> at w=1e-12: >= %.2f, increasing as w decreases'%(coef,Bk,coef*mp.log(1/w0)+Bk))
# --- Case U: mU >= L(1-th)/th - 1 - w(1+phis)/(1-phis) - a1 term - top term
a1=(iv.mpf(ell_hi**2)*W/((PHS-2*th*A)**2*Rmin)).b/(2*TH)
lin=(W*(1+PHS)/(1-PHS)).b
topcoef=mp.mpf((iv.mpf(ell_hi**2)/(th**2*D*Rmin)).b)
p=ell_lo*(1-TH)/TH-2      # exponent of w in the top term (w<1, ell>=L)
top=topcoef*mp.exp(-kb*(1-TH)/TH+C1)*w0**p/TH
a1=lo(a1);lin=lo(lin);top=lo(top);LL=lo((L*(1-TH)/TH).a)
print('U: exponent p=%.3f; on (0,w0]: a1<=%.3g lin<=%.3g top<=%.3g; mU >= %.4f'%(p,a1,lin,top,LL-1-a1-lin-top))

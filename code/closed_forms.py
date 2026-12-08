# closed_forms.py -- paper numbers that come from closed-form expressions (no search, no proof step).
# Usage (from code/):  python3 closed_forms.py      (about 10 seconds; needs mpmath and numpy, no stored table)
# mpmath at 40 digits unless noted; the area shares use a 1,161 x 535 grid in double precision.
#
# Numbers of the paper it gives, in the order printed:
#   phi_s = 0.7329, phi_u = 1.3782 (Section 3.2); beta*phi_s*phi_u = 1; the constant c*.
#   Lemma 30 (F1): phi_s^2 (1-phi_s) / (4 (1+phi_s)(phi_u-1)) = 0.055 < phi_u - phi_s = 0.645.
#   Table 4: Nyquist limit +0.270, +0.266, +0.299, +0.410, +0.492 and MSV -0.100, -0.216, -0.977, +1.264, +1.000
#            at rho = 0, 0.3, 0.6, 0.9, 1.
#   Section "Numerical results": (1+phi_u)/(phi_u-phi_s) = 3.686; predicted pair impacts 0.332, 0.385, 0.492;
#            limit formula of the one-period hike -0.074.
#   2 phi_s/(1+phi_s) (the threshold of Proposition 15).
#   Theorem 42, proof: 1 - sqrt(1 - phi_s/(1-WMAX)) = 0.607413...
#   Table 5: theta_H(w) = 0.0285, 0.059, 0.1275, 0.206, 0.295, 0.394, 0.503, 0.560 and 0.580 at WMAX;
#            Section 8.4: theta >= 0.5802 covers every w.
#   Proposition 45: the double WMAX lies 9.3e-17 below the true value.
#   Section "Numerical results": J(WMAX) = 0.674.
#   Abstract, introduction, Sections 8.4 and "The computer-assisted step": 61.2% of the window lies in the
#            closed-form region H, 13.5% lies outside H with N* >= 12; that set has theta <= 0.144
#            (lower edge of cell 12 at WMAX = 0.1443).
#   Section "The computer-assisted step": N in [12, 62] (ln(A/D) at WMAX divided by theta = 0.03).
#   Theorem 41: third term of the bound at w0 = 1e-12 is about 1e-470 (constants C <= 1.14e4 e^29.24 / theta,
#            p = 40.686 of the derivation).
import mpmath as mp, numpy as np
mp.mp.dps = 40
b, s, k = mp.mpf('0.99'), mp.mpf(1), mp.mpf('0.1')
bb = 1 + b + s*k; ds = mp.sqrt(bb**2 - 4*b)
PHS = (bb - ds)/(2*b); PHU = (bb + ds)/(2*b); WMAX = (1 - PHS)/2
print('phis', mp.nstr(PHS, 8), 'phiu', mp.nstr(PHU, 8), 'beta*phis*phiu', mp.nstr(b*PHS*PHU, 10))
cst = s*k/(b*(PHU - PHS))
print('c* =', mp.nstr(cst, 8))
# Lemma F1 numbers
den = 4*(1 + PHS)*(PHU - 1)
print('Lemma F1: phis^2(1-phis)/den =', mp.nstr(PHS**2*(1 - PHS)/den, 4), ' phiu-phis =', mp.nstr(PHU - PHS, 4))
# Table 4: Nyquist limit and MSV (Corollary 10)
lim = lambda r: s*k*(1 + PHU)/(b*(PHU - PHS)*(1 + r)*(PHU - r))
msv = lambda r: -s*k/(b*(r - PHS)*(r - PHU))
for r in ['0', '0.3', '0.6', '0.9', '1']:
    r = mp.mpf(r); print('rho', r, 'Nyquist limit %+.4f  MSV %+.4f' % (float(lim(r)), float(msv(r))))
print('c*(1+1/phiu) =', mp.nstr(cst*(1 + 1/PHU), 6), '  (1+phiu)/(phiu-phis) =', mp.nstr((1 + PHU)/(PHU - PHS), 6))
# pair family prediction (1+rho)/(1-2 rho cos w + rho^2) in the phis term, w = pi/2
for r in ['0.3', '0.6', '0.9']:
    r = mp.mpf(r); v = cst*((1 + r)/(1 + r**2) + 1/(PHU - r)); print('pair prediction rho', r, mp.nstr(v, 4))
# all-pass family, one-period hike at date 1: limit formula (sum (-1)^k i_k + sum i_k phiu^{-k-1})
print('blip at t=1 limit formula', mp.nstr(cst*(-1 + 1/PHU**2), 4))
# threshold of Proposition 15
print('2phis/(1+phis) =', mp.nstr(2*PHS/(1 + PHS), 6))
# theta >= 0.6075 bound (Theorem 42)
print('1-sqrt(1-phis/(1-WMAX)) =', mp.nstr(1 - mp.sqrt(1 - PHS/(1 - WMAX)), 8))
# theta_H table (Table 5)
def thH(w):
    w = mp.mpf(w); return 1 - mp.exp(-mp.log((1 - w)*(1 - PHS)/(1 - w - PHS))/(1 - w*PHS/(1 - PHS)))
print('theta_H:', [(w, mp.nstr(thH(w), 5)) for w in ['0.01', '0.02', '0.04', '0.06', '0.08', '0.10', '0.12', '0.13']], 'WMAX', mp.nstr(thH(WMAX), 6))
# gap between the double WMAX (as computed in fv.py) and the true WMAX
bbf = 1 + 0.99 + 0.1; dsf = np.sqrt(bbf**2 - 4*0.99); phsf = (bbf - dsf)/(2*0.99); fvW = (1 - phsf)/2
print('fv.WMAX float', repr(float(fvW)), ' true - float =', mp.nstr(WMAX - mp.mpf(fvW), 3))
# J(WMAX)
J = lambda w: mp.polylog(2, -w/(1 - w)) - mp.polylog(2, -w/(1 - w - PHS))
print('J(WMAX) =', mp.nstr(J(WMAX), 5))
# area shares on a 1,161 x 535 grid of [0.03,0.61] x [0,WMAX]
TH = np.linspace(0.03, 0.61, 1161); W = np.linspace(0.0, float(WMAX), 535)
phs = float(PHS)
t, w = np.meshgrid(TH, W, indexing='ij')
A = 1 - w; D = A - phs
with np.errstate(all='ignore'):
    G = w*phs/(1 - phs) + np.log(A*(1 - phs)/D)/(-np.log(1 - t))
H = (t <= phs) & (G <= 1)
q = 1 - t
Ns = np.zeros_like(t, dtype=int)
for n in range(400): Ns += (A*(1 - q**(n + 1)) < phs)
print('grid points', t.size, ' H share %.4f' % H.mean(), ' not-H & 2<=N*<=11 %.4f' % ((~H) & (Ns >= 2) & (Ns <= 11)).mean(),
      ' not-H & N*>=12 %.4f' % ((~H) & (Ns >= 12)).mean(), ' not-H & N*<=1 %.4f' % ((~H) & (Ns <= 1)).mean())
sel = (~H) & (Ns >= 12)
print('  N*>=12 below curve: theta max %.4f, w min %.4f' % (t[sel].max(), w[sel].min()))
# theta at the lower edge of cell 12 at w = WMAX (end of the 13.5% region)
print('theta on lower edge N=12 at WMAX', mp.nstr(1 - (1 - PHS/(1 - WMAX))**(mp.mpf(1)/12), 5))
# upper end of the N range in the strip theta in [0.03, 0.144]: ln(A/D) at WMAX divided by 0.03
ell = mp.log((1 - WMAX)/(1 - WMAX - PHS))
print('ln(A/D) at WMAX', mp.nstr(ell, 5), ' divided by 0.03:', mp.nstr(ell/mp.mpf('0.03'), 4))
# Theorem 41, third term at w0 = 1e-12: C*w0^p with C <= 1.14e4 e^{29.24}/theta, p = 40.686
p = mp.mpf('40.686'); C = mp.mpf('1.14e4')*mp.e**mp.mpf('29.24')/mp.mpf('0.03')
print('top term bound C*w0^p =', mp.nstr(C*mp.mpf(10)**(-12*p), 3))

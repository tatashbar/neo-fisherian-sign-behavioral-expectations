# Powers of the all-pass symbol: a determinate, constant-preserving convolution operator for which a
# nonincreasing rate path lowers inflation on impact (the proposition "The Fisherian sign does not
# extend to nonincreasing paths" in the section of numerical results).
#
# Symbol:  a(t) = B_c(t)^k,  B_c(t) = (1 + c/t)/(1 + c t),  0 < c < 1,  k = 1, 2, ...
# Path:    i = (1, 1, 0, 0, ...).
#
# Exact value.  For phi in {phis, phiu},
#     a(t) - phi = t^(-k) Q(t) / (1 + c t)^k,     Q(t) = (t + c)^k - phi t^k (1 + c t)^k,
# and Q has k roots r_1..r_k inside the unit disc and k outside.  The Wiener-Hopf factorization
# a - phi = b_- b_+ with b_-(t) = prod_j (1 - r_j/t) gives, for a path i,
#     ((T(a) - phi)^(-1) i)_0 = sum_n beta_n i_n / b_+(0),   sum_n beta_n s^n = 1/prod_j (1 - r_j s),
#     b_+(0) = c^k / prod_j (-r_j).
# For i = (1,1,0,...) this is  W(phi) = (1 + sum_j r_j) prod_j (-r_j) / c^k,  and
#     pi_0 = cstar [ W(phis) - W(phiu) ].
# As c -> 1, pi_0 -> cstar (1 - k + 1/phiu) for k >= 2.
#
# Confirmation.  The same number from finite sections of the Toeplitz matrix (NumPy, double precision).
#
# Needs: Python 3, NumPy, mpmath.   Run:  python allpass_power.py
import numpy as np
import mpmath as mp

mp.mp.dps = 40

BETA, SIGMA, KAPPA = mp.mpf("0.99"), mp.mpf(1), mp.mpf("0.1")
S = 1 + BETA + SIGMA * KAPPA
PHIS = (S - mp.sqrt(S * S - 4 * BETA)) / (2 * BETA)
PHIU = (S + mp.sqrt(S * S - 4 * BETA)) / (2 * BETA)
CSTAR = SIGMA * KAPPA / (BETA * (PHIU - PHIS))


def polymul(p, q):
    """Product of two polynomials given as coefficient lists, lowest degree first."""
    r = [mp.mpf(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def polypow(p, k):
    r = [mp.mpf(1)]
    for _ in range(k):
        r = polymul(r, p)
    return r


def inside_roots(c, k, phi):
    """The k roots of Q(t) = (t + c)^k - phi t^k (1 + c t)^k in the open unit disc."""
    q = polypow([c, mp.mpf(1)], k) + [mp.mpf(0)] * k           # (t + c)^k, padded to degree 2k
    for j, b in enumerate(polypow([mp.mpf(1), c], k)):         # (1 + c t)^k
        q[j + k] -= phi * b
    roots = mp.polyroots(q[::-1], maxsteps=2000, extraprec=400)
    ins = [r for r in roots if abs(r) < 1]
    out = [r for r in roots if abs(r) > 1]
    assert len(ins) == k and len(out) == k, "the symbol is not determinate"
    return ins


def row0(c, k, phi, nk):
    """First nk entries of row 0 of (T(a) - phi)^(-1)."""
    ins = inside_roots(c, k, phi)
    bplus0 = c ** k
    for r in ins:
        bplus0 /= -r
    ser = [mp.mpc(1)] + [mp.mpc(0)] * (nk - 1)                 # power series of 1/prod(1 - r s)
    for r in ins:
        new, acc = [], mp.mpc(0)
        for n in range(nk):
            acc = acc * r + ser[n]
            new.append(acc)
        ser = new
    out = [x / bplus0 for x in ser]
    assert max(abs(mp.im(x)) for x in out) < mp.mpf(10) ** -30
    return [mp.re(x) for x in out]


def impact_exact(c, k, path):
    """pi_0 for a path with finitely many nonzero entries."""
    ks = row0(c, k, PHIS, len(path))
    ku = row0(c, k, PHIU, len(path))
    return CSTAR * sum((a - b) * i for a, b, i in zip(ks, ku, path))


def impact_ar1_exact(c, k, rho):
    """pi_0 for the path rho^n: cstar [1/G_s(rho) + 1/G_u(rho)] of the Fisherian-impact theorem."""
    tot = mp.mpf(0)
    for phi, sign in ((PHIS, 1), (PHIU, -1)):
        ins = inside_roots(c, k, phi)
        val = mp.mpc(1) / c ** k
        for r in ins:
            val *= -r / (1 - r * rho)
        tot += sign * mp.re(val)
    return CSTAR * tot


def winding(c, k, phi, m=1 << 14):
    t = np.exp(2j * np.pi * np.arange(m + 1) / m)
    v = ((1 + c / t) / (1 + c * t)) ** k - phi
    return int(round(np.sum(np.angle(v[1:] / v[:-1])) / (2 * np.pi)))


def impact_finite_section(c, k, n, m=1 << 16):
    """pi_0 for i = (1,1,0,...) from the n-by-n finite section of T(a)."""
    t = np.exp(2j * np.pi * np.arange(m) / m)
    coef = (np.fft.fft(((1 + c / t) / (1 + c * t)) ** k) / m).real   # coef[j] multiplies t^j
    idx = np.arange(n)[:, None] - np.arange(n)[None, :]              # entry (row, col) multiplies t^(row-col)
    e = coef[idx % m]
    phis, phiu, cstar = float(PHIS), float(PHIU), float(CSTAR)
    i = np.zeros(n)
    i[0] = i[1] = 1.0
    us = np.linalg.solve(e - phis * np.eye(n), i)
    uu = np.linalg.solve(phiu * np.eye(n) - e, i)
    return cstar * (us[0] + uu[0])


if __name__ == "__main__":
    print("phis = %s  phiu = %s  cstar = %s" % (mp.nstr(PHIS, 15), mp.nstr(PHIU, 15), mp.nstr(CSTAR, 15)))
    print()
    print("Impact pi_0 of the path i = (1,1,0,0,...) for the symbol a = B_c^k")
    print("%2s %6s %9s %18s %15s %15s %12s" % ("k", "c", "winding", "exact", "section 2000", "section 3000", "AR(1) 0.5"))
    cases = [(1, "0.9"), (1, "0.99"), (2, "0.9"), (2, "0.97"), (2, "0.99"), (2, "0.999"),
             (3, "0.9"), (3, "0.99"), (3, "0.999"), (4, "0.5"), (4, "0.9")]
    for k, cs in cases:
        c = mp.mpf(cs)
        wn = (winding(float(c), k, float(PHIS)), winding(float(c), k, float(PHIU)))
        ex = impact_exact(c, k, [1, 1])
        ar = impact_ar1_exact(c, k, mp.mpf("0.5"))
        if float(c) <= 0.99:
            f2 = "%+.8f" % impact_finite_section(float(c), k, 2000)
            f3 = "%+.8f" % impact_finite_section(float(c), k, 3000)
        else:
            f2 = f3 = "-"
        print("%2d %6s %9s %18s %15s %15s %12s" % (k, cs, "(%d,%d)" % wn, mp.nstr(ex, 10), f2, f3, mp.nstr(ar, 6)), flush=True)
    print()
    print("Limit c -> 1 of pi_0 for i = (1,1,0,...):  cstar (1 - k + 1/phiu) for k >= 2")
    for k in (2, 3, 4):
        lim = CSTAR * (1 - k + 1 / PHIU)
        near = impact_exact(mp.mpf("0.99999"), k, [1, 1])
        print("  k = %d: limit %s   value at c = 0.99999: %s" % (k, mp.nstr(lim, 10), mp.nstr(near, 10)))
    print("  k = 1: limit cstar (1 + 1/phiu)/phiu = %s   value at c = 0.99999: %s"
          % (mp.nstr(CSTAR * (1 + 1 / PHIU) / PHIU, 10), mp.nstr(impact_exact(mp.mpf("0.99999"), 1, [1, 1]), 10)))
    print()
    print("Inside roots of Q for k = 2, phi = phis, as c -> 1 (they tend to -1):")
    for cs in ("0.9", "0.99", "0.999", "0.9999"):
        rs = inside_roots(mp.mpf(cs), 2, PHIS)
        print("  c = %-7s" % cs, "  ".join(mp.nstr(r, 8) for r in rs))

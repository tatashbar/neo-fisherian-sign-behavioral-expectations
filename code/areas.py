# Closed-form numbers quoted in the paper for the sticky-information family at the calibration
# beta = 0.99, sigma = 1, kappa = 0.1:
#   - the shares of the parameter window [0.03, 0.61] x (0, WMAX) settled by each part of the proof of
#     the single-crossing theorem (closed-form region, corner tables, box check);
#   - the curve theta_H(w) of the closed-form region;
#   - the largest theta at which N* >= 12 and at which N* >= 2.
# The shares are integrals over w of lengths in theta, computed with the midpoint rule on 2,000,000
# values of w; they are computed numbers, not proved ones.
# Needs: Python 3, NumPy.   Run:  python areas.py
import numpy as np

beta, sk = 0.99, 0.1
S = 1 + beta + sk
d = np.sqrt(S * S - 4 * beta)
phs = (S - d) / (2 * beta)
wmax = (1 - phs) / 2


def theta_H(w):
    """G(theta, w) <= 1 if and only if theta >= theta_H(w)."""
    i = np.log((1 - w) * (1 - phs) / (1 - w - phs))
    return 1 - np.exp(-i / (1 - w * phs / (1 - phs)))


def theta_edge(n, w):
    """N* >= n if and only if theta < theta_edge(n, w), i.e. alpha_(n-1) < phis."""
    return 1 - ((1 - w - phs) / (1 - w)) ** (1.0 / n)


if __name__ == "__main__":
    nw = 2000000
    w = (np.arange(nw) + 0.5) / nw * wmax
    lo, hi = 0.03, 0.61
    tH, t2, t12 = theta_H(w), theta_edge(2, w), theta_edge(12, w)
    one, zero = np.full(nw, 1.0), np.zeros(nw)

    def share(a, b):
        """Share of the window with a(w) <= theta < b(w)."""
        return np.mean(np.clip(np.minimum(b, hi) - np.maximum(a, lo), 0, None)) / (hi - lo)

    print("phis = %.16f   WMAX = (1 - phis)/2 = %.16f" % (phs, wmax))
    print()
    print("Shares of the window [0.03, 0.61] x (0, WMAX)")
    print("  closed-form region, theta >= theta_H(w)            %.4f" % share(tH, one))
    print("  N* <= 1                                            %.4f  (inside the closed-form region: %s)"
          % (share(t2, one), bool(np.all(tH <= t2))))
    print("  2 <= N* <= 11 below theta_H (corner tables)        %.4f" % share(t12, np.minimum(tH, t2)))
    print("  N* >= 12 below theta_H (box check)                 %.4f" % share(zero, np.minimum(tH, t12)))
    print("  sum of the three parts                             %.4f"
          % (share(tH, one) + share(t12, np.minimum(tH, t2)) + share(zero, np.minimum(tH, t12))))
    print()
    print("Largest theta with N* >= 12 (w -> WMAX): %.6f" % theta_edge(12, wmax))
    print("Largest theta with N* >= 2  (w -> WMAX): %.6f" % theta_edge(2, wmax))
    print("theta_H(WMAX) = %.6f" % theta_H(wmax))
    print()
    print("The curve theta_H(w)")
    for x in (0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.13, wmax):
        print("  w = %.4f   theta_H = %.5f" % (x, theta_H(x)))

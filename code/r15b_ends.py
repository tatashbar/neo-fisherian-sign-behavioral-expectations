# End intervals for the evaluation behind Theorem "Small theta" (theta = 0.03).
#
# r15b.py evaluates the two margins on 2,933 w-intervals from 10^-12 to the 30-digit value of
# WMAX = (1 - phis)/2, and r16b.py treats (0, 10^-12] with 10^-12 rounded at 40 digits.  Neither
# end point is an exact number, so this program evaluates the same function r15b.check on two
# intervals that overlap both ends:
#   [0.99e-12, 1.01e-12]            (contains every rounding of 10^-12)
#   [WMAX - 0.0002, WMAX + 1e-20]   (reaches above the true WMAX; nothing in the formulas is
#                                    singular at WMAX, where D = w > 0)
# It prints lower bounds of the Case U margin, the Case E/X margin and chi - J on each.
# Needs mpmath and, through the import of r15b.py, SciPy and NumPy.
#
# usage: python r15b_ends.py
import mpmath as mp
import r15b  # prints its three comparison lines with quadrature on import

mp.mp.dps = 30
ends = [
    ("lower end", mp.mpf("0.99e-12"), mp.mpf("1.01e-12")),
    ("upper end", r15b.WMAX - mp.mpf("0.0002"), r15b.WMAX + mp.mpf(10) ** -20),
]
ok = True
for name, w1, w2 in ends:
    mU, mE, d = r15b.check(w1, w2)
    ok = ok and mU > 0 and mE > 0 and d > 0
    print("%s  w in [%s, %s]" % (name, mp.nstr(w1, 22), mp.nstr(w2, 22)))
    print("   Case U margin >= %.3f   Case E/X margin >= %.3f   chi - J >= %.4f"
          % (float(mU), float(mE), float(d)))
print("RESULT:", "PASS" if ok else "FAIL")

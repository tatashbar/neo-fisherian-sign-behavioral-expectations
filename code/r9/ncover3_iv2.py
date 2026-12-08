# Corner tables: interval check of every stored row, with exact end points and a top edge that is
# above the true WMAX.
#
# ncover3_iv.py checks every row with mpmath.iv at 30 digits, but two of its steps are done in the
# ordinary mpmath context, which that program leaves at its default of 15 digits (53 bits):
#   (a) the end points of the 30-digit enclosures are copied with mp.mpf(z.a), mp.mpf(z.b), which rounds
#       them to the nearest 53-bit number;
#   (b) the widened top edge WUP = mp.mpf(WTRUE.b) + 1e-25 is formed at 53 bits, so the term 1e-25 is
#       lost and WUP is the 53-bit number nearest the true WMAX = (1 - phis)/2.  That number is
#       1.02e-17 BELOW the true WMAX, so the rows at the top edge were checked up to a value just
#       below the true WMAX, not above it.
# This program runs the same tests (the functions of ncover3_iv.py, imported unchanged) with
#   - the ordinary context at 50 digits (169 bits), more than the 30-digit intervals carry, so that
#     every end point is copied exactly;
#   - the top edge WUP = (float WMAX) + 2**-50, a binary number that is above the true WMAX; this is
#     asserted below with the 30-digit enclosure of the true value;
#   - a row with test M counted as passed only if its margin exceeds 1e-30.  The margin of test M is
#     the result of three additions or subtractions and one product done in the ordinary context (in
#     B4lo and in check of ncover3_iv.py); their terms are at most N in size whenever the margin is
#     positive, so at 50 digits their rounding error is below 1e-45.  Tests H, T4 and "empty" compare
#     exact end points.
#
# The stored tables are NOT unpickled: they are read with the opcode walker of tiling_check.py.
#
# Needs: Python 3, mpmath, NumPy (through fv.py).
# Run from this folder:
#   python ncover3_iv2.py ncover3_2_7.pkl
#   python ncover3_iv2.py ncover3_8_12.pkl 8 9 10 11
import sys
import time
from multiprocessing import Pool

import mpmath as mp

mp.mp.dps = 50                       # must be set before any end point is copied

import ncover3_iv as base            # its main block does not run on import
from tiling_check import read_table

assert mp.mp.prec >= mp.iv.prec + 32, (mp.mp.prec, mp.iv.prec)

WUP = base.FWMAX + 2.0 ** -50        # exact in double precision
assert mp.mpf(WUP) - mp.mpf(base.FWMAX) == mp.mpf(2) ** -50
assert mp.mpf(WUP) > mp.mpf(base.WTRUE.b), "top edge is not above the true WMAX"
assert mp.mpf(base.FWMAX) < mp.mpf(base.WTRUE.a), "float WMAX is not below the true WMAX"
base.WUP = mp.mpf(WUP)

EPS = mp.mpf("1e-30")


def check2(args):
    label, ok, margin = base.check(args)
    ok = bool(ok)
    if label == "M":
        ok = ok and bool(margin > EPS)
    return label, ok, margin


if __name__ == "__main__":
    path = sys.argv[1]
    table = read_table(path)
    cells = [int(a) for a in sys.argv[2:]] or sorted(table)
    print("ordinary context: %d digits (%d bits); interval context: %d digits (%d bits)"
          % (mp.mp.dps, mp.mp.prec, mp.iv.dps, mp.iv.prec))
    print("float WMAX            = %s" % mp.nstr(mp.mpf(base.FWMAX), 25))
    print("true WMAX lies in       [%s, %s]" % (mp.nstr(mp.mpf(base.WTRUE.a), 25), mp.nstr(mp.mpf(base.WTRUE.b), 25)))
    print("top edge used (WUP)   = %s   (above the true WMAX by %s)"
          % (mp.nstr(mp.mpf(WUP), 25), mp.nstr(mp.mpf(WUP) - mp.mpf(base.WTRUE.b), 3)))
    all_ok = True
    t0 = time.time()
    with Pool(4) as pool:
        for N in cells:
            rows = [(N, ta, tb, wa, wb, r) for ta, tb, wa, wb, r, _m in table[N]]
            out = pool.map(check2, rows, chunksize=8)
            bad = [(rw, o) for rw, o in zip(rows, out) if not o[1]]
            margins = [o[2] for o in out if o[2] is not None]
            count = {}
            for rw in rows:
                count[rw[5]] = count.get(rw[5], 0) + 1
            top = sum(1 for rw in rows if rw[4] == base.FWMAX)
            all_ok = all_ok and not bad
            print("N*", N, "rows", len(rows), "nonempty", len(margins),
                  "H", count.get("H", 0), "M", count.get("M", 0), "T4", count.get("T4", 0),
                  "empty", count.get("empty", 0), "top rows widened", top, "FAILED", len(bad),
                  "smallest margin", mp.nstr(min(margins), 4) if margins else "-",
                  "  (%.0f s)" % (time.time() - t0), flush=True)
            for rw, o in bad[:5]:
                print("  fail", rw, o, flush=True)
    print("RESULT:", "PASS: every row of N* = %s passes" % ", ".join(str(n) for n in cells) if all_ok else "FAIL")

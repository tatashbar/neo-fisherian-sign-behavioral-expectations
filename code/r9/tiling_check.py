# Corner tables: do the stored rows of each cell N* = N cover the starting rectangle without a hole?
#
# ncover3.py builds the rows of a cell by repeated bisection of [0.03, 0.62] x [0, WMAX] (floats) and
# stores them; ncover3_iv2.py checks every stored row in interval arithmetic but does not check that the
# rows cover the rectangle.  This program checks the cover, in exact rational arithmetic
# (fractions.Fraction of the stored floats):
#   1. the rows of a cell are exactly the leaves of ONE bisection tree of the starting rectangle
#      (every node that is not a stored row is split at an interior point into four children, down to
#      stored rows; no stored row is left over; no row occurs twice), so they cover it with no hole;
#   2. the areas of the rows add up exactly to the area of the starting rectangle;
#   3. the rows that touch the top edge w = (float WMAX) cover the whole theta range.  The float WMAX lies
#      below the true (1 - phis)/2; ncover3_iv2.py checks these rows on rectangles widened to a top edge
#      above the true value, so the strip between the two values is covered as well.  That the true value
#      lies in (float WMAX, float WMAX + 1e-16) is checked here from the sign of the quadratic
#      0.99 x^2 - 2.09 x + 1 at x = 1 - 2w, in rational arithmetic;
#   4. the starting rectangle contains 0.03 <= theta <= 0.61.
#
# The stored tables are pickle files that hold NumPy scalars.  They are NOT unpickled here: the file is
# read opcode by opcode with pickletools, only the opcodes listed below are accepted, and a NumPy
# float64 is rebuilt from its eight stored bytes with struct.  No code from the file is executed.
#
# Needs: Python 3 (standard library only).
# Run from this folder:  python tiling_check.py ncover3_2_7.pkl ncover3_8_12.pkl
import math
import pickletools
import struct
import sys
from fractions import Fraction

USED_CELLS = range(2, 12)          # the cells N* = 2..11 used in the paper


def read_table(path):
    """Decode {N: [(ta, tb, wa, wb, label, margin), ...]} without unpickling."""
    data = open(path, "rb").read()
    stack, memo, marks = [], {}, []
    scalar, dtype = ("global", "scalar"), ("global", "dtype")
    for op, arg, _pos in pickletools.genops(data):
        n = op.name
        if n in ("PROTO", "FRAME", "STOP"):
            continue
        if n == "MEMOIZE":
            memo[len(memo)] = stack[-1]
        elif n in ("BINGET", "LONG_BINGET"):
            stack.append(memo[arg])
        elif n == "MARK":
            marks.append(len(stack))
        elif n == "EMPTY_DICT":
            stack.append({})
        elif n == "EMPTY_LIST":
            stack.append([])
        elif n in ("BININT1", "BININT", "BINFLOAT", "SHORT_BINUNICODE"):
            stack.append(arg)
        elif n == "SHORT_BINBYTES":
            stack.append(bytes(arg))
        elif n == "NONE":
            stack.append(None)
        elif n == "NEWTRUE":
            stack.append(True)
        elif n == "NEWFALSE":
            stack.append(False)
        elif n == "STACK_GLOBAL":
            name = stack.pop()
            module = stack.pop()
            if (module, name) == ("numpy._core.multiarray", "scalar"):
                stack.append(scalar)
            elif (module, name) == ("numpy", "dtype"):
                stack.append(dtype)
            else:
                raise ValueError("unexpected global %s.%s" % (module, name))
        elif n == "TUPLE":
            m = marks.pop()
            t = tuple(stack[m:])
            del stack[m:]
            stack.append(t)
        elif n == "TUPLE2":
            b = stack.pop()
            a = stack.pop()
            stack.append((a, b))
        elif n == "TUPLE3":
            c = stack.pop()
            b = stack.pop()
            a = stack.pop()
            stack.append((a, b, c))
        elif n == "REDUCE":
            args = stack.pop()
            f = stack.pop()
            if f == dtype:
                if args[0] != "f8":
                    raise ValueError("unexpected dtype %r" % (args,))
                stack.append(("dtype", args))
            elif f == scalar:
                dt, raw = args
                if dt[0] != "dtype" or len(raw) != 8:
                    raise ValueError("unexpected scalar")
                stack.append(struct.unpack("<d", raw)[0])
            else:
                raise ValueError("unexpected REDUCE")
        elif n == "BUILD":
            state = stack.pop()                 # state of the dtype object: little-endian float64
            if "<" not in state:
                raise ValueError("unexpected dtype state %r" % (state,))
        elif n == "APPENDS":
            m = marks.pop()
            items = stack[m:]
            del stack[m:]
            stack[-1].extend(items)
        elif n == "SETITEMS":
            m = marks.pop()
            items = stack[m:]
            del stack[m:]
            for i in range(0, len(items), 2):
                stack[-1][items[i]] = items[i + 1]
        else:
            raise ValueError("opcode %s is not accepted" % n)
    if len(stack) != 1 or not isinstance(stack[0], dict):
        raise ValueError("unexpected file layout")
    return stack[0]


def float_wmax():
    """The float WMAX of fv.py, computed in the same order of operations."""
    beta, kap = 0.99, 0.1
    bb = 1 + beta + kap
    phs = (bb - math.sqrt(bb ** 2 - 4 * beta)) / (2 * beta)
    return (1 - phs) / 2


def quad(w):
    """100 * (0.99 x^2 - 2.09 x + 1) at x = 1 - 2w, exactly; it is negative iff phis < x < phiu."""
    x = 1 - 2 * Fraction(w)
    return 99 * x * x - 209 * x + 100


def check_cell(rows, root):
    """Return (ok, message) for the rows of one cell."""
    rect = {}
    for r in rows:
        key = tuple(r[:4])
        if not all(isinstance(v, float) and math.isfinite(v) for v in key):
            return False, "a row has a corner that is not a finite float"
        if key in rect:
            return False, "row %r occurs twice" % (key,)
        if not (Fraction(key[0]) < Fraction(key[1]) and Fraction(key[2]) < Fraction(key[3])):
            return False, "row %r is not a rectangle" % (key,)
        rect[key] = r[4]
    used, depth_max, stack = set(), 0, [(root, 0)]
    while stack:
        node, d = stack.pop()
        if node in rect:
            used.add(node)
            depth_max = max(depth_max, d)
            continue
        if d >= 60:
            return False, "hole: %r is not covered by stored rows" % (node,)
        ta, tb, wa, wb = node
        tm, wm = (ta + tb) / 2, (wa + wb) / 2            # the split points of ncover3.cover
        if not (Fraction(ta) < Fraction(tm) < Fraction(tb) and Fraction(wa) < Fraction(wm) < Fraction(wb)):
            return False, "split point of %r is not interior" % (node,)
        for child in ((ta, tm, wa, wm), (tm, tb, wa, wm), (ta, tm, wm, wb), (tm, tb, wm, wb)):
            stack.append((child, d + 1))
    left_over = len(rect) - len(used)
    if left_over:
        return False, "%d stored rows are not leaves of the bisection tree" % left_over
    area = sum((Fraction(k[1]) - Fraction(k[0])) * (Fraction(k[3]) - Fraction(k[2])) for k in rect)
    area_root = (Fraction(root[1]) - Fraction(root[0])) * (Fraction(root[3]) - Fraction(root[2]))
    if area != area_root:
        return False, "areas of the rows do not add up to the area of the rectangle"
    top = sorted(k for k in rect if k[3] == root[3])
    if not top or top[0][0] != root[0] or top[-1][1] != root[1] or any(a[1] != b[0] for a, b in zip(top, top[1:])):
        return False, "the rows at the top edge do not cover the theta range"
    labels = {}
    for lab in rect.values():
        labels[lab] = labels.get(lab, 0) + 1
    return True, "%d leaves of one bisection tree, deepest split %d, areas add up exactly, %d rows at the top edge; labels %s" % (
        len(rect), depth_max, len(top), " ".join("%s:%d" % kv for kv in sorted(labels.items())))


if __name__ == "__main__":
    fw = float_wmax()
    root = (0.03, 0.62, 0.0, fw)
    ok_all = True
    print("starting rectangle: theta in [%r, %r], w in [%r, %r] (floats, taken as exact binary numbers)" % root)
    c1 = Fraction(root[0]) <= Fraction(3, 100) and Fraction(root[1]) >= Fraction(61, 100)
    print("contains 0.03 <= theta <= 0.61:", c1)
    c2 = quad(fw) < 0 and quad(Fraction(fw) + Fraction(1, 10 ** 16)) > 0 and 1 - 2 * Fraction(fw) < 1
    print("true (1 - phis)/2 lies strictly between float WMAX and float WMAX + 1e-16:", c2)
    ok_all = ok_all and c1 and c2
    seen = set()
    for path in sys.argv[1:]:
        table = read_table(path)
        for n in sorted(table):
            ok, msg = check_cell(table[n], root)
            fails = sum(1 for r in table[n] if r[4] not in ("empty", "H", "M", "T4"))
            if n in USED_CELLS:
                seen.add(n)
                ok = ok and fails == 0
                ok_all = ok_all and ok
                print("%s  N* = %2d  %s  %s; rows with another label: %d" % (path, n, "OK  " if ok else "FAIL", msg, fails))
            else:
                print("%s  N* = %2d  (not used in the paper)  tiling %s  %s; rows with another label: %d"
                      % (path, n, "OK" if ok else "FAIL", msg, fails))
    missing = [n for n in USED_CELLS if n not in seen]
    if missing:
        ok_all = False
        print("cells not found in the files given:", missing)
    print("RESULT:", "PASS: for every N* from 2 to 11 the stored rows cover the starting rectangle" if ok_all else "FAIL")
    sys.exit(0 if ok_all else 1)

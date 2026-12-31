"""Exact orbit certificates for the five-eighths comparisons. Standard library only."""
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "half-cut"))
from verify import check, classify, columns
sys.path.insert(0, str(ROOT.parent / "coupled"))
from prove import Poly

SCALE = 10**10
CASES = {
    "top": ((0, Q(".45")), (Q(".125"),)),
    "broad": ((Q(".08"), Q(".45")), (0, Q(".125"))),
    "middle": ((Q(".04"), Q(".08")), (0,)),
    "tail": ((Q(".013"), Q(".04")), (0,)),
    "fixed": ((Q(".005"), Q(".013")), (0,)),
    "move": ((Q(".0045"), Q(".013")), (0,)),
}
CHILD = ("whole", "outside")


def scalars(key, left, right, i, j):
    x = Poly([left, right-left])
    if key == "mixed":
        check(right <= Q(".1") or left >= Q(".1"), "straddling a change of formula")
        h = x*Q(1, 5) if right <= Q(".1") else Poly(Q(".02"))
        n = 2-x
        e, z = Q(".41")*i, Q(".16")*j
        a = x+h
        target = n-(1-a)+(1-a)**4+a**4+3*h*(1-h)**2-Q("2.64")*e*z
        if left >= Q(121, 400):
            target -= Q(".15")*(x-Q(121, 400))
        else:
            check(right <= Q(121, 400), "straddling the last change")
    elif key in CHILD:
        n = (3 if key == "whole" else 2)-x
        e = 0 if key == "whole" else (Q(1, 8) if i else Q(1, 10)*x)
        z = Q(1, 8) if key == "whole" else e
        target = (2 if key == "whole" else 1)+(1-x)**4+x**4+(1-2*x)**4+(3*x-1)**4-Q(7, 4)*e**2
    else:
        e, z = CASES[key][0][i], CASES[key][1][j]
        offset = 2 if key == "top" else 1
        n = offset+x
        cost = Q(7, 4)*e*(z if key in ("top", "broad") else e)
        target = offset+x**4+(1-x)**4+(2*x-1)**4+(2-3*x)**4+(5*x-3)**4-cost
    # N^4 times (B - F - weighted tests), before multiplying by linear weights.
    factors = [n**4*target, -n**8, -n**4, -n**3, -n**2, (z-1)*n**2, n**4,
               (e-n)*n**2, n**4, target, -n**4]
    if key == "move":
        # Subtract 1.125e - .00225 - M2.
        factors.extend([(n-Q("1.125")*e+Q(".00225"))*n**4, -2*n**6, n**7])
    parts = [f.homogeneous() for f in factors]
    den = lcm(*(t.denominator for part in parts for t in part))
    return den, [[int(t*den) for t in row] for row in zip(*parts)]


def nodes(key, start, stop):
    grid = []
    for filename in sorted(ROOT.glob(key+"-*.json")):
        for x, pairs in json.loads(filename.read_bytes()):
            weights = {}
            for a, v in pairs:
                check(type(a) is type(v) is int and a not in weights and
                      0 <= a < stop+6+(key == "move"), "index")
                check(v > 0 or (start <= a < stop and v < 0), "multiplier")
                weights[a] = v
            grid.append((Q(x), weights))
    xs = [x for x, _ in grid]
    check(xs and xs == sorted(set(xs)), "order")
    if key == "mixed":
        check((xs[0], xs[-1]) == (Q(1, 22), Q(3, 8)) and {Q(".1"), Q(121, 400)} <= set(xs),
              "mixed interval")
    elif key in CHILD:
        check((xs[0], xs[-1]) == (Q(1, 3), Q(2, 5)), "child interval")
    else:
        check((xs[0], xs[-1]) == (Q(3, 5), Q(5, 8)), "parent interval")
    return grid


def check_box(key, one, square, tables, bits):
    ne = 1 if key == "whole" else 2
    nz = 2 if key == "mixed" else (1 if key in CHILD else len(CASES[key][1]))
    path = 426*ne*nz
    edge = path+(102 if key in CHILD else 204)
    rect = edge+26*nz
    grid = nodes(key, edge, rect)
    minimum, count = None, 0
    for i, j in product(range(ne), range(nz)):
        offsets = (426*(i+ne*j), path if key in CHILD else path+102*i, edge+26*j, rect)
        last = None
        for x, weights in grid:
            columns = [[SCALE*arr[r] for r in range(192)] for arr in (one, square)]
            for table, start in zip(tables, offsets):
                for part in zip(*table):
                    row = [0]*192
                    for a, col in enumerate(part, start):
                        if a in weights:
                            for r, value in col.items():
                                row[r] += weights[a]*value
                    columns.append(row)
            if key == "move":
                columns.extend([[weights.get(rect+6, 0)*col[r] for r in range(192)]
                                for col in (one, *bits)])
            now = list(zip(*columns))
            if last is not None:
                den, polys = scalars(key, last, x, i, j)
                zero = [0]*len(columns)
                for k, (a, b) in enumerate(zip(polys+[zero], [zero]+polys)):
                    for r, (low, high) in enumerate(zip(prev, now)):
                        val = sum(u*v for u, v in zip(a, low))+sum(u*v for u, v in zip(b, high))
                        check(val > 0, (key, last, x, i, j, k, r))
                        floor = 10**12*val//(den*SCALE*one[r]*comb(9, k))
                        minimum = floor if minimum is None else min(minimum, floor)
                        count += 1
            last, prev = x, now
    print(key, count//(1920*ne*nz), "segments,", count, "coefficients, floor", minimum, flush=True)
    if key == "mixed":
        check((count, minimum) == (322560, 3770171047), "mixed margin")
    return count


if __name__ == "__main__":
    ids = classify()
    bits = [Counter(ids[m] for m in range(65536) if m & mask == mask) for mask in (1, 17)]
    data = columns()
    print("Strictly positive:", sum(check_box(key, *data, bits) for key in (sys.argv[1:] or [*CASES, *CHILD])))

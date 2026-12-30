"""Exact orbit certificates for the coupled comparisons. Standard library only."""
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

SCALE = 10**10
A, B, C, D, E = map(Q, ("1/3", "3/8", "2/5", "3/7", "9/20"))
CASES = {
    "top": ((0, Q(".38")), (Q(".085"), Q(".108"))),
    "broad": ((Q(".04"), Q(".38")), (0, Q(".085"))),
    "tail": ((Q(".021"), Q(".04")), (0,)),
    "move": ((Q(".006"), Q(".021")), (0,)),
}


CHILD = {"lower": 0, "ramp": 1, "lowcap": 2, "hic": 3, "last": 4}


class Poly:
    """Ordinary powers of the segment coordinate, degree at most eight."""
    def __init__(self, a):
        self.c = a if isinstance(a, list) else [a]

    def __add__(self, other):
        v = other.c if isinstance(other, Poly) else [other]
        size = max(len(self.c), len(v))
        return Poly([i+j for i, j in zip(self.c+[0]*(size-len(self.c)), v+[0]*(size-len(v)))])

    __radd__ = __add__

    def __mul__(self, other):
        v = other.c if isinstance(other, Poly) else [other]
        out = [0]*(len(self.c)+len(v)-1)
        for i, a in enumerate(self.c):
            for j, b in enumerate(v):
                out[i+j] += a*b
        return Poly(out)

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __pow__(self, n):
        ans = Poly(1)
        for _ in range(n):
            ans *= self
        return ans

    def homogeneous(self):
        check(len(self.c) <= 9, "degree")
        return [sum(v*comb(8-i, k-i) for i, v in enumerate(self.c) if i <= k)
                for k in range(9)]


def scalars(key, left, right, i, j):
    x = Poly([left, right-left])
    if key in CHILD:
        n = 3-x
        h = Q(".16")*x
        e = z = [0, h, h+Q(".014"), h+Q(".027"), h+Q(".042"), Q(".125")][CHILD[key]+i]
        target = 2+(1-x)**4+2*x**4-2*e**2*(1+e)
    else:
        e, z = CASES[key][0][i], CASES[key][1][j]
        offset = 2 if key == "top" else 1
        n = offset+x
        t = 1-2*x
        if right <= B:
            extra = t**4+2*(3*x-1)**4
        elif right <= D:
            check(left >= C, "gap")
            extra = 2*t**4+(5*x-2)**4
        else:
            check(left >= D, "kink")
            extra = 3*t**4
        cost = Q("1.70")*e*z if key in ("top", "broad") else 2*e**2+Q(8, 3)*e**3
        target = offset+2*x**4+extra-cost
    # N^4 times (B - F - weighted tests), before multiplying by linear weights.
    factors = [n**4*target, -n**8, -n**4, -n**3, -n**2, (z-1)*n**2, n**4,
               (e-n)*n**2, n**4, target, -n**4]
    if key == "move":
        # Subtract 1.15e - .003 - M2.
        factors.extend([(n-Q("1.15")*e+Q(".003"))*n**4, -2*n**6, n**7])
    if key == "lower":
        # Subtract F - t - 2 M2 for the outside square in the growth proof.
        t = n-(2*n+Q("4.25"))*e-Q(".002")
        factors.extend([(t+2*n)*n**4, -4*n**6, 2*n**7, -n**8])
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
                      0 <= a < stop+6+(key in ("move", "lower")), "index")
                check(v > 0 or (start <= a < stop and v < 0), "multiplier")
                weights[a] = v
            grid.append((Q(x), weights))
    xs = [x for x, _ in grid]
    check(xs == sorted(set(xs)), "order")
    if key in CHILD:
        check((xs[0], xs[-1]) == (Q(1, 22), A), "child interval")
        return grid
    check((xs[0], xs[-1]) == (A, E) and {B, C, D} <= set(xs), "range")
    check(xs[xs.index(B)+1] == C, "unused knot")
    return grid


def check_box(key, one, square, tables, bits):
    nz = 1 if key in CHILD else len(CASES[key][1])
    path = 852*nz
    edge = path+(102 if key in CHILD else 204)
    rect = edge+26*nz
    grid = nodes(key, edge, rect)
    minimum, count = None, 0
    for i, j in product(range(2), range(nz)):
        offsets = (426*(i+2*j), path if key in CHILD else path+102*i, edge+26*j, rect)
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
            if key in ("move", "lower"):
                observables = (one, *bits, square) if key == "lower" else (one, *bits)
                columns.extend([[weights.get(rect+6, 0)*col[r] for r in range(192)]
                                for col in observables])
            now = list(zip(*columns))
            if last is not None and (last, x) != (B, C):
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
    print(key, count//(3840*nz), "segments,", count, "coefficients, floor", minimum, flush=True)
    return count


if __name__ == "__main__":
    ids = classify()
    bits = [Counter(ids[m] for m in range(65536) if m & mask == mask) for mask in (1, 17)]
    data = columns()
    print("Strictly positive:", sum(check_box(key, *data, bits) for key in (sys.argv[1:] or [*CASES, *CHILD])))

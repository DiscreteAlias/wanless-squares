"""Exact orbit certificates for the quotient-two comparisons. Standard library only."""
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
    "top": ((0, Q(".442")), (Q(".125"),)),
    "broad": ((Q(".08"), Q(".442")), (0, Q(".125"))),
    "middle": ((Q(".04"), Q(".08")), (0,)),
    "tail": ((Q(".013"), Q(".04")), (0,)),
    "move": ((Q(".004"), Q(".013")), (0,)),
}
OUTSIDE = {"first": 0, "second": 1, "third": 2, "fourth": 3}
CHILD = ["whole", *OUTSIDE]
A, B, C, D = map(Q, ("1/22", "9/70", "23/100", "1/3"))


def scalars(key, left, right, i, j):
    x = Poly([left, right-left])
    if key in CHILD:
        if right <= B:
            h = Q(".61")*x
        elif right <= C:
            check(left >= B, "first kink")
            h = Q(".027")+Q(".4")*x
        else:
            check(left >= C, "second kink")
            h = Q(".119")
        lower = 1+(1-x)**4+2*x**4
        if key == "whole":
            n, e, z, target = 3-x, 0, h, 1+lower
        else:
            n = 2-x
            u = Q(".31")*x
            e = z = [Q(".14")*x, Q(".225")*x, u, Q("1/2")*(u+h), h][OUTSIDE[key]+i]
            target = lower-Q("7/4")*e**2
    else:
        e, z = CASES[key][0][i], CASES[key][1][j]
        offset = 2 if key == "top" else 1
        n = offset+x
        cost = Q("7/4")*e*(z if key in ("top", "broad") else e)
        target = offset+x**4+(1-x)**4+2*(2*x-1)**4-cost
    # N^4 times (B - F - weighted tests), before multiplying by linear weights.
    factors = [n**4*target, -n**8, -n**4, -n**3, -n**2, (z-1)*n**2, n**4,
               (e-n)*n**2, n**4, target, -n**4]
    if key == "move":
        # Subtract 1.125e - .002 - M2.
        factors.extend([(n-Q("1.125")*e+Q(".002"))*n**4, -2*n**6, n**7])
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
    check(xs == sorted(set(xs)), "order")
    if key in CHILD:
        check((xs[0], xs[-1]) == (A, D) and {B, C} <= set(xs), "child interval")
    else:
        check((xs[0], xs[-1]) == (Q(".51"), Q(".60")), "parent interval")
    return grid


def check_box(key, one, square, tables, bits):
    ne = 1 if key == "whole" else 2
    nz = 1 if key in CHILD else len(CASES[key][1])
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
    return count


if __name__ == "__main__":
    ids = classify()
    bits = [Counter(ids[m] for m in range(65536) if m & mask == mask) for mask in (1, 17)]
    data = columns()
    print("Strictly positive:", sum(check_box(key, *data, bits) for key in (sys.argv[1:] or [*CASES, *CHILD])))

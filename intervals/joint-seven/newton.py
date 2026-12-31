"""Check the joint repair comparison by integer finite differences.

Use the independent orbit counts and monomial-checked difference transform
from the cut audit. Evaluate the new rational tests directly at s=t/(1+t)
and recover Bernstein coefficients from the polynomial in t.
"""
from fractions import Fraction as Q
from itertools import product
from json import loads
from math import comb, factorial, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
audit = run_path(str(HERE.parents[1]/"checks"/"cut_audit"/"newton.py"))
observations, inverse = audit["observations"], audit["inverse"]
SCALE = 10**10

A, B, H, J = Q(2, 3), Q(9, 13), Q(4, 9), Q(1, 2)
# Endpoints of the ratio and deficiency, cap corners, segment count.
U = 0, Q(1, 8)
CASES = {
    "top":    (A, B, "0", ".45", (Q(1, 8),), 10),
    "broad":  (A, B, ".08", ".18", U, 5),
    "midlo":  (A, B, ".18", ".205", U, 19),
    "midhi":  (A, B, ".215", ".27", U, 13),
    "left":   (A, B, ".205", ".215", (0, Q(1, 25)), 8),
    "right":  (A, B, ".205", ".215", (Q(".07"), Q(1, 8)), 20),
    "center": (A, Q(689, 1000), ".205", ".215", (Q(".04"), Q(".07")), 23),
    "middle": (A, B, ".04", ".08", (0,), 4),
    "tail":   (A, B, ".013", ".04", (0,), 3),
    "move":   (A, B, ".0021", ".013", (0,), 28),
    "whole":  (H, J, "0", "0", (Q(1, 8),), 8),
    "above":  (J, Q(13, 25), "0", "0", (Q(1, 8),), 3),
    "child":  (H, J, ".016", ".125", (0,), 9),
    "offset": (J, Q(13, 25), ".016", ".125", (0,), 8),
}
MOVE = {"move", "child", "offset"}


FLOORS = {
    "top": 206313307,
    "broad": 3789178959,
    "midlo": 162092621,
    "midhi": 268155907,
    "left": 408045399,
    "right": 132874169,
    "center": 134622727,
    "middle": 3917582210,
    "tail": 1749968957,
    "move": 128574502,
    "whole": 36230235477,
    "above": 9677127404,
    "child": 180350485,
    "offset": 2303587422,
}


def factors(key, x, e, z):
    n = (2 if key in ("top", "whole", "above") else 1)+x
    force = e if CASES[key][4] == (0,) else z
    price = (Q("1.7") if key == "center" else Q("1.75"))*e*force
    if key in ("above", "offset", "whole", "child"):
        score = x**4+min(x, 1-x)**4-Q(3, 500)
    else:
        score = x**4+2*(1-x)**4+3*(x-2*(1-x))**4
    bound = n-x+score-price
    # The first two entries price orbit size and rectangle hits.
    # The next six are the factors for minus the four test classes.
    out = [n**4*bound*SCALE, -n**8*SCALE,
           n**2, n**3, n**4, z*n**2, e*n**2, bound]
    if (key in MOVE):
        eta = Q(CASES[key][2])
        # Negative moment price, using the orbit counts for 1, U00, U00 U01.
        out += [n**4*(n-(Q(223, 200) if key == "move" else Q(211, 200))*e+eta/2), -2*n**6, n**7]
    return out


def knots(key, folder, edge):
    lo, hi, _, _, _, segments = CASES[key]
    end = edge + 26*len(CASES[key][4])
    stop = end+6+(key in MOVE)
    points = []
    for path in sorted(folder.glob(key+"-*.json")):
        for name, items in loads(path.read_bytes()):
            assert type(name) is str
            assert len(items) == len(dict(items))
            for k, v in items:
                assert type(k) is type(v) is int and 0 <= k < stop
                assert v > 0 or (edge <= k < end and v < 0)
            points.append((Q(name), dict(items)))
    assert len(points) == segments+1
    assert points[0][0] == lo and points[-1][0] == hi
    assert all(a < b for (a, _), (b, _) in zip(points, points[1:]))
    return points


def scores(key, prices, totals, basis, offsets):
    rows = [[size, hits]+[0]*6 for size, hits, _, _ in totals]
    for (group, k), terms in basis.items():
        w = prices.get(offsets[group]+k, 0)
        if w:
            for (orbit, index), count in terms.items():
                rows[orbit][index+2] += w*count
    if (key in MOVE):
        w = prices.get(1088, 0)
        for row, (size, _, cell, pair) in zip(rows, totals):
            row.extend((w*size, w*cell, w*pair))
    return rows


def verify(key, totals, basis, inv, folder=HERE):
    _, _, low, high, caps, segments = CASES[key]
    es = sorted({Q(low), Q(high)})
    kernel = len(es)*len(caps)*426
    edge = kernel+len(es)*102
    nodes = knots(key, folder, edge)
    weights = sum(len(w) for _, w in nodes)
    negatives = sum(v < 0 for _, w in nodes for v in w.values())
    best, checked = 10**50, 0
    for (i, e), (j, z) in product(enumerate(es), enumerate(caps)):
        offsets = [426*(len(es)*j+i), kernel+102*i, edge+26*j, edge+26*len(caps)]
        left, prices = nodes[0]
        first = scores(key, prices, totals, basis, offsets)
        for right, prices in nodes[1:]:
            last = scores(key, prices, totals, basis, offsets)
            values = [factors(key, (left+t*right)/(1+t), e, z) for t in range(10)]
            common = lcm(*(v.denominator for sample in values for v in sample))
            # The linearly interpolated weight vector contributes 1/(1+t).
            # Clearing it leaves a factor (1+t)^8 for the degree-nine transform.
            table = [[(1+t)**8*v.numerator*(common//v.denominator) for v in sample]
                     for t, sample in enumerate(values)]
            for a, b in zip(first, last):
                data = [sum((p+t*q)*f for p, q, f in zip(a, b, sample, strict=True))
                        for t, sample in enumerate(table)]
                for k, row in enumerate(inv):
                    c = sum(u*v for u, v in zip(row, data))
                    assert c > 0, (key, left, right, e, z, k)
                    denominator = factorial(9)*comb(9, k)*common*a[0]*SCALE
                    best = min(best, 10**12*c//denominator)
                    checked += 1
            left, first = right, last
    assert best == FLOORS[key]
    assert checked == 1920*segments*len(caps)*len(es)
    print(key, segments, checked, best, weights, negatives, flush=True)
    return segments, checked, weights, negatives


if __name__ == "__main__":
    args = (*observations(), inverse())
    result = tuple(map(sum, zip(*(verify(key, *args) for key in CASES))))
    print("Segments, positive coefficients, prices, negative edge prices", result)
    assert result == (161, 935040, 44422, 1172)

"""Check the two-thirds comparison by integer finite differences.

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

A, B, C, D, E, F = map(Q, ["5/8", ".635", ".645", ".655", ".66", "2/3"])
# Endpoints of x and deficiency, cap corners, segment count.
CASES = {
    "top":    (A, F, "0",     ".45",  (Q(1, 8),), 63),
    "broad":  (A, F, ".08",   ".45",  (0, Q(1, 8)), 7),
    "middle": (A, F, ".04",   ".08",  (0,), 4),
    "tail":   (A, F, ".013",  ".04",  (0,), 6),
    "mv0":    (A, B, ".00465", ".013", (0,), 14),
    "mv1":    (B, C, ".0044",  ".013", (0,), 16),
    "mv2":    (C, D, ".0036",  ".013", (0,), 20),
    "mv3":    (D, E, ".00255", ".013", (0,), 7),
    "mv4":    (E, F, ".0021",  ".013", (0,), 7),
}


# Floor of the least orbit-mean coefficient multiplied by 10^12.
FLOORS = {
    "top": 2979151856, "broad": 4851601407, "middle": 8462923952,
    "tail": 648106028, "mv0": 139116680, "mv1": 467384391,
    "mv2": 530174866, "mv3": 37464060, "mv4": 663631867,
}


def factors(key, x, e, z):
    n = (2 if key == "top" else 1)+x
    price = Q(7, 4)*e*(z if key in ("top", "broad") else e)
    score = x**4+(1-x)**4+(2*x-1)**4+2*(2-3*x)**4
    bound = n-x+score-price
    # The first two entries price orbit size and rectangle hits.
    # The next six are the factors for minus the four test classes.
    out = [n**4*bound*SCALE, -n**8*SCALE,
           n**2, n**3, n**4, z*n**2, e*n**2, bound]
    if key.startswith("mv"):
        eta = Q(CASES[key][2])
        # Negative moment price, using the orbit counts for 1, U00, U00 U01.
        out += [n**4*(n-Q("1.115")*e+eta/2), -2*n**6, n**7]
    return out


def knots(key, folder, edge):
    lo, hi, _, _, _, segments = CASES[key]
    end = edge + 26*len(CASES[key][4])
    stop = end+6+key.startswith("mv")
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
    if key.startswith("mv"):
        w = prices.get(1088, 0)
        for row, (size, _, cell, pair) in zip(rows, totals):
            row.extend((w*size, w*cell, w*pair))
    return rows


def verify(key, totals, basis, inv, folder=HERE):
    _, _, low, high, caps, segments = CASES[key]
    kernel = 2*len(caps)*426
    edge = kernel+2*102
    nodes = knots(key, folder, edge)
    weights = sum(len(w) for _, w in nodes)
    negatives = sum(v < 0 for _, w in nodes for v in w.values())
    best, checked = 10**50, 0
    for (i, e), (j, z) in product(enumerate([Q(low), Q(high)]), enumerate(caps)):
        offsets = [426*(2*j+i), kernel+102*i, edge+26*j, edge+26*len(caps)]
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
    assert best == FLOORS[key] and checked == 3840*segments*len(caps)
    print(key, segments, checked, best, weights, negatives, flush=True)
    return segments, checked, weights, negatives


if __name__ == "__main__":
    args = (*observations(), inverse())
    result = tuple(map(sum, zip(*(verify(key, *args) for key in CASES))))
    print("Segments, positive coefficients, prices, negative edge prices", result)
    assert result == (144, 579840, 39307, 1324)

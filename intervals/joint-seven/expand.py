"""Exact orbit certificates for the joint repair comparisons. Standard library only."""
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
    "top": ("0 .45", ".125"),
    "broad": (".08 .18", "0 .125"),
    "midlo": (".18 .205", "0 .125"),
    "midhi": (".215 .27", "0 .125"),
    "left": (".205 .215", "0 .04"),
    "right": (".205 .215", ".07 .125"),
    "center": (".205 .215", ".04 .07"),
    "middle": (".04 .08", "0"),
    "tail": (".013 .04", "0"),
    "move": (".0021 .013", "0"),
    "whole": ("0", ".125"),
    "above": ("0", ".125"),
    "child": (".016 .125", "0"),
    "offset": (".016 .125", "0"),
}
CASES = {key: (tuple(map(Q, es.split())), tuple(map(Q, zs.split())))
         for key, (es, zs) in CASES.items()}
DOMAINS = {key: (Q(2, 3), Q(9, 13)) for key in CASES}
DOMAINS["center"] = Q(2, 3), Q(".689")
DOMAINS["whole"] = DOMAINS["child"] = Q(4, 9), Q(1, 2)
DOMAINS["above"] = DOMAINS["offset"] = Q(1, 2), Q(".52")
MOVE = {"move": Q("1.115"), "child": Q("1.055"), "offset": Q("1.055")}


def scalars(key, left, right, i, j):
    x = Poly([left, right-left])
    e, z = CASES[key][0][i], CASES[key][1][j]
    offset = 2 if key in ("top", "whole", "above") else 1
    n = offset+x
    cost = Q(7, 4)*e*(z if key in ("top", "broad", "midlo", "midhi", "left", "right") else e)
    if key == "center":
        cost = Q("1.7")*e*z
    if key in ("whole", "child"):
        value = 2*x**4-Q(".006")
    elif key in ("above", "offset"):
        value = x**4+(1-x)**4-Q(".006")
    else:
        value = x**4+2*(1-x)**4+3*(3*x-2)**4
    target = offset+value-cost
    # N^4 times (B - F - weighted tests), before multiplying by linear weights.
    factors = [n**4*target, -n**8, -n**4, -n**3, -n**2, (z-1)*n**2, n**4,
               (e-n)*n**2, n**4, target, -n**4]
    if key in MOVE:
        eta = CASES[key][0][0]
        factors.extend([(n-MOVE[key]*e+eta/2)*n**4, -2*n**6, n**7])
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
                      0 <= a < stop+6+(key in MOVE), "index")
                check(v > 0 or (start <= a < stop and v < 0), "multiplier")
                weights[a] = v
            grid.append((Q(x), weights))
    xs = [x for x, _ in grid]
    check(xs and xs == sorted(set(xs)), "order")
    check((xs[0], xs[-1]) == DOMAINS[key], "domain")
    return grid


def check_box(key, one, square, tables, bits):
    ne, nz = map(len, CASES[key])
    path = 426*ne*nz
    edge = path+102*ne
    rect = edge+26*nz
    grid = nodes(key, edge, rect)
    minimum, count = None, 0
    for i, j in product(range(ne), range(nz)):
        offsets = (426*(i+ne*j), path+102*i, edge+26*j, rect)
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
            if key in MOVE:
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
    print("Strictly positive:", sum(check_box(key, *data, bits) for key in (sys.argv[1:] or CASES)))

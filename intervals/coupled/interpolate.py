"""Independent interpolation check with the labeled-word counts from half-cut."""
import json
import sys
from fractions import Fraction as F
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "half-cut"))
from replay import dot, frequencies, integerize, interpolation, require

UNIT = 10**10
CASES = {
    "top": (2, (0, 380), (85, 108), 63, 2753549931),
    "broad": (1, (40, 380), (0, 85), 44, 192656382),
    "tail": (1, (21, 40), (0,), 23, 335403658),
    "move": (1, (6, 21), (0,), 50, 39771018),
}


def basis(case, offset, x, e, z):
    n = offset+x
    t = 1-2*x
    if 3*x >= 1 and 8*x <= 3:
        bonus = t**4+2*(x-t)**4
    elif 5*x >= 2 and 7*x <= 3:
        bonus = 2*t**4+(x-2*t)**4
    else:
        require(7*x >= 3 and 20*x <= 9)
        bonus = 3*t**4
    cost = 17*z*e/10 if case in ("top", "broad") else e*e*(6+8*e)/3
    bound = offset+2*x**4+bonus-cost
    r = 1/n
    values = [bound, -n**4, -r, 1-r, -r*r, r*(1-r), -(1-r)**2]
    for a in ((1-z)/n**2, (n-e)/n**2):
        values.extend([-a, 1-a])
    values.extend([bound/n**4, bound/n**4-1])
    if case == "move":
        values.extend([n-(1150*e-3)/1000, -2*n**2, n**3])
    return integerize([n**4*v for v in values])


def observations(case, group, prices, i, j, nz):
    first = 426*(i+2*j)
    path = 852*nz
    edge = path+204
    rect = edge+26*nz
    layout = {"single": (2, first), "pair": (4, first), "walk": (7, path+102*i),
              "total": (9, edge+26*j), "cycle": (11, rect)}
    for orbit in group:
        row = [UNIT*orbit["mass", 0], UNIT*orbit["trace", 0]]+[0]*11
        for key, count in orbit.items():
            if len(key) == 3:
                kind, hits, code = key
                out, off = layout[kind]
                row[out+hits] += prices.get(off+code, 0)*count
        if case == "move":
            row.extend(prices.get(rect+6, 0)*orbit[tag, 0] for tag in ("mass", "cell", "pair11"))
        yield row


def replay(case, args, groups, inverse):
    offset, es, zs, pieces, answer = args
    nodes = []
    signed = range(852*len(zs)+204, 878*len(zs)+204)
    for file in sorted(HERE.glob(case+"-*.json")):
        for x, pairs in json.loads(file.read_bytes()):
            require(len(dict(pairs)) == len(pairs))
            for a, v in pairs:
                require(type(a) is type(v) is int and 0 <= a < signed.stop+6+(case == "move"))
                require(a in signed or v >= 0)
            nodes.append((F(x), dict(pairs)))
    xs = [x for x, _ in nodes]
    require(len(xs) == pieces+2 and xs == sorted(set(xs)))
    require(3*xs[0] == 1 and 20*xs[-1] == 9 and F(3, 7) in xs)
    require((F(3, 8), F(2, 5)) in zip(xs, xs[1:]))
    best = 10**24
    for i, e in enumerate(es):
        for j, z in enumerate(zs):
            left = None
            for right, w in nodes:
                now = list(observations(case, groups, w, i, j, len(zs)))
                if left is not None and left != F(3, 8):
                    vals = [basis(case, offset, left+(right-left)*k/9, F(e, 1000), F(z, 1000))
                            for k in range(10)]
                    scale = lcm(*(d for d, _ in vals))
                    for low, high in zip(prev, now):
                        samples = [((9-k)*dot(row, low)+k*dot(row, high))*(scale//d)
                                   for k, (d, row) in enumerate(vals)]
                        for den, row in inverse:
                            c = dot(samples, row)
                            require(c > 0)
                            best = min(best, 10**12*c//(9*scale*low[0]*den))
                prev, left = now, right
    print(case, "interpolated floor", best, flush=True)
    require(best == answer)


if __name__ == "__main__":
    groups, inverse = frequencies(), interpolation()
    for key in sys.argv[1:] or CASES:
        replay(key, CASES[key], groups, inverse)

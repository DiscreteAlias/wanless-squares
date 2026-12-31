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
# Endpoint units are 1/10000.
Z = 0, 1250
CASES = {
    "top": (2, (0, 4500), (1250,)),
    "broad": (1, (800, 1800), Z),
    "midlo": (1, (1800, 2050), Z),
    "midhi": (1, (2150, 2700), Z),
    "left": (1, (2050, 2150), (0, 400)),
    "right": (1, (2050, 2150), (700, 1250)),
    "center": (1, (2050, 2150), (400, 700)),
    "middle": (1, (400, 800), (0,)),
    "tail": (1, (130, 400), (0,)),
    "move": (1, (21, 130), (0,)),
    "whole": (2, (0,), (1250,)),
    "above": (2, (0,), (1250,)),
    "child": (1, (160, 1250), (0,)),
    "offset": (1, (160, 1250), (0,)),
}
FEES = {"move": 23, "child": 11, "offset": 11}
EXPECTED = {
    "top": (10, 206313307),
    "broad": (5, 3789178959),
    "midlo": (19, 162092621),
    "midhi": (13, 268155907),
    "left": (8, 408045399),
    "right": (20, 132874169),
    "center": (23, 134622727),
    "middle": (4, 3917582210),
    "tail": (3, 1749968957),
    "move": (28, 128574502),
    "whole": (8, 36230235477),
    "above": (3, 9677127404),
    "child": (9, 180350485),
    "offset": (8, 2303587422),
}


def basis(case, offset, x, e, z):
    e, z = F(e, 10000), F(z, 10000)
    n = offset+x
    if case in ("middle", "tail", "move", "child", "offset"):
        cost = 7*e*e/4
    else:
        cost = (F(17, 10) if case == "center" else F(7, 4))*e*z
    y = 1-x
    bound = offset+x**4-cost
    if case in ("whole", "above", "child", "offset"):
        bound += min(x, y)**4-F(6, 1000)
    else:
        bound += 2*y**4+3*(x-2*y)**4
    r = 1/n
    values = [bound, -n**4, -r, 1-r, -r*r, r*(1-r), -(1-r)**2]
    for a in ((1-z)/n**2, (n-e)/n**2):
        values.extend([-a, 1-a])
    values.extend([bound/n**4, bound/n**4-1])
    if (case in FEES):
        values.extend([n-(200+FEES[case])*e/200+F(CASES[case][1][0], 20000), -2*n**2, n**3])
    return integerize([n**4*v for v in values])


def observations(case, group, prices, i, j, nz):
    ne = len(CASES[case][1])
    first = 426*(i+ne*j)
    path = 426*ne*nz
    edge = path+102*ne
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
        if (case in FEES):
            row.extend(prices.get(rect+6, 0)*orbit[tag, 0] for tag in ("mass", "cell", "pair11"))
        yield row


def replay(case, args, groups, inverse):
    offset, es, zs = args
    nodes = []
    edge = len(es)*(426*len(zs)+102)
    signed = range(edge, edge+26*len(zs))
    for file in sorted(HERE.glob(case+"-*.json")):
        for x, pairs in json.loads(file.read_bytes()):
            require(len(dict(pairs)) == len(pairs))
            for a, v in pairs:
                require(type(a) is type(v) is int and 0 <= a < signed.stop+6+((case in FEES)))
                require(v > 0 or (a in signed and v < 0))
            nodes.append((F(x), dict(pairs)))
    xs = [x for x, _ in nodes]
    require(xs and xs == sorted(set(xs)))
    if case in ("whole", "child"):
        require(9*xs[0] == 4 and 2*xs[-1] == 1)
    elif case in ("above", "offset"):
        require(2*xs[0] == 1 and 25*xs[-1] == 13)
    else:
        require(3*xs[0] == 2 and xs[-1] == (F(689, 1000) if case == "center" else F(9, 13)))
    best = 10**24
    for i, e in enumerate(es):
        for j, z in enumerate(zs):
            left = None
            for right, w in nodes:
                now = list(observations(case, groups, w, i, j, len(zs)))
                if left is not None:
                    vals = [basis(case, offset, left+(right-left)*k/9, e, z)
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
    require((len(xs)-1, best) == EXPECTED[case])


if __name__ == "__main__":
    groups, inverse = frequencies(), interpolation()
    for key in sys.argv[1:] or CASES:
        replay(key, CASES[key], groups, inverse)

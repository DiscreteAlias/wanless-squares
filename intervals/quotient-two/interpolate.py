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
    "top": (2, (0, 442), (125,)),
    "broad": (1, (80, 442), (0, 125)),
    "middle": (1, (40, 80), (0,)),
    "tail": (1, (13, 40), (0,)),
    "move": (1, (4, 13), (0,)),
}
CHILD = {
    "whole": (3, (0,), (0,)),
    "first": (2, (0, 1), (0,)),
    "second": (2, (1, 2), (0,)),
    "third": (2, (2, 3), (0,)),
    "fourth": (2, (3, 4), (0,)),
}
EXPECTED = {
    "whole": (161, 434461498),
    "first": (41, 607973707),
    "second": (36, 123904803),
    "third": (43, 337697633),
    "fourth": (64, 1039894969),
    "broad": (19, 555160807),
    "middle": (11, 2694966567),
    "tail": (32, 251215358),
    "top": (52, 808719757),
    "move": (47, 111516604),
}


def basis(case, offset, x, e, z):
    if case in CHILD:
        n = offset-x
        cap = min(610*x, 27+400*x, F(119))/1000
        if offset == 3:
            e, z = F(0), cap
        else:
            e = z = [140*x, 225*x, 310*x, 155*x+500*cap, 1000*cap][e]/1000
        bound = offset-1+(1-x)**4+2*x**4-7*e*e/4
    else:
        e, z = F(e, 1000), F(z, 1000)
        n = offset+x
        cost = 7*e*(z if case in ("top", "broad") else e)/4
        y = 1-x
        bound = offset+y**4+x**4+2*(x-y)**4-cost
    r = 1/n
    values = [bound, -n**4, -r, 1-r, -r*r, r*(1-r), -(1-r)**2]
    for a in ((1-z)/n**2, (n-e)/n**2):
        values.extend([-a, 1-a])
    values.extend([bound/n**4, bound/n**4-1])
    if case == "move":
        values.extend([n-(1125*e-2)/1000, -2*n**2, n**3])
    return integerize([n**4*v for v in values])


def observations(case, group, prices, i, j, nz):
    first = 426*(i+2*j)
    path = 426 if case == "whole" else 852*nz
    edge = path+(102 if case in CHILD else 204)
    rect = edge+26*nz
    layout = {"single": (2, first), "pair": (4, first), "walk": (7, path if case in CHILD else path+102*i),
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
    offset, es, zs = args
    nodes = []
    signed = range(954, 980) if case in CHILD else range(852*len(zs)+204, 878*len(zs)+204)
    if case == "whole":
        signed = range(528, 554)
    for file in sorted(HERE.glob(case+"-*.json")):
        for x, pairs in json.loads(file.read_bytes()):
            require(len(dict(pairs)) == len(pairs))
            for a, v in pairs:
                require(type(a) is type(v) is int and 0 <= a < signed.stop+6+(case == "move"))
                require(a in signed or v >= 0)
            nodes.append((F(x), dict(pairs)))
    xs = [x for x, _ in nodes]
    require(xs == sorted(set(xs)))
    if case in CHILD:
        require(22*xs[0] == 1 and 3*xs[-1] == 1)
        require(F(9, 70) in xs and F(23, 100) in xs)
    else:
        require(100*xs[0] == 51 and 5*xs[-1] == 3)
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
    CASES.update(CHILD)
    for key in sys.argv[1:] or CASES:
        replay(key, CASES[key], groups, inverse)

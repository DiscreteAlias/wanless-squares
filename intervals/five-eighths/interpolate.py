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
    "top": (2, (0, 900), (250,)),
    "broad": (1, (160, 900), (0, 250)),
    "middle": (1, (80, 160), (0,)),
    "tail": (1, (26, 80), (0,)),
    "fixed": (1, (10, 26), (0,)),
    "move": (1, (9, 26), (0,)),
}
CHILD = {
    "whole": (3, (0,), (0,)),
    "outside": (2, (0, 1), (0,)),
}
EXPECTED = {
    "top": (25, 3929878114),
    "broad": (8, 769549140),
    "middle": (2, 4335235529),
    "tail": (4, 2937323312),
    "fixed": (46, 254278208),
    "move": (42, 137326755),
    "whole": (36, 5456832141),
    "outside": (8, 2919832694),
}


def basis(case, offset, x, e, z):
    if case == "mixed":
        n = 2-x
        e, z = F(e, 100), F(z, 100)
        h = min(F(1, 50), x/5)
        v = n-1-h
        bound = 1+h+v**4+(1-v)**4+3*h-6*h*h+3*h**3-66*e*z/25
        bound -= max(0, 400*x-121)*F(3, 8000)
    elif case in CHILD:
        n = offset-x
        if offset == 3:
            e, z = F(0), F(1, 8)
        else:
            e = z = F(1, 8) if e else x/10
        y = 1-x
        bonus = y**4+x**4+(y-x)**4+(2*x-y)**4
        bound = offset-1+bonus-7*e*e/4
    else:
        e, z = F(e, 2000), F(z, 2000)
        n = offset+x
        cost = 7*e*(z if case in ("top", "broad") else e)/4
        y = 1-x
        r, s = x-y, y-(x-y)
        bound = offset+y**4+x**4+r**4+s**4+(r-s)**4-cost
    r = 1/n
    values = [bound, -n**4, -r, 1-r, -r*r, r*(1-r), -(1-r)**2]
    for a in ((1-z)/n**2, (n-e)/n**2):
        values.extend([-a, 1-a])
    values.extend([bound/n**4, bound/n**4-1])
    if case == "move":
        values.extend([n-(4500*e-9)/4000, -2*n**2, n**3])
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
    require(xs and xs == sorted(set(xs)))
    if case == "mixed":
        require(22*xs[0] == 1 and 8*xs[-1] == 3 and F(1, 10) in xs and F(".3025") in xs)
    elif case in CHILD:
        require(3*xs[0] == 1 and 5*xs[-1] == 2)
    else:
        require(5*xs[0] == 3 and 8*xs[-1] == 5)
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
    want = (42, 3770171047) if case == "mixed" else EXPECTED[case]
    require((len(xs)-1, best) == want)


if __name__ == "__main__":
    groups, inverse = frequencies(), interpolation()
    CASES.update(CHILD)
    for key in sys.argv[1:] or CASES:
        args = (2, (0, 41), (0, 16)) if key == "mixed" else CASES[key]
        replay(key, args, groups, inverse)

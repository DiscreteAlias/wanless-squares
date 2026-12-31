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
}
# Units of 1/20000 for the five movement rows.
for j, cutoff in enumerate([93, 88, 72, 51, 42]):
    CASES[f"mv{j}"] = (1, (cutoff, 260), (0,))
LIMITS = [F(t, 200) for t in (125, 127, 129, 131, 132)]+[F(2, 3)]
EXPECTED = {
    "top": (63, 2979151856),
    "broad": (7, 4851601407),
    "middle": (4, 8462923952),
    "tail": (6, 648106028),
    "mv0": (14, 139116680),
    "mv1": (16, 467384391),
    "mv2": (20, 530174866),
    "mv3": (7, 37464060),
    "mv4": (7, 663631867),
}


def basis(case, offset, x, e, z):
    unit = 20000 if case.startswith("mv") else 2000
    e, z = F(e, unit), F(z, unit)
    n = offset+x
    cost = 7*e*(z if case in ("top", "broad") else e)/4
    y = 1-x
    r, s = x-y, y-(x-y)
    bound = offset+y**4+x**4+r**4+s**4+s**4-cost
    r = 1/n
    values = [bound, -n**4, -r, 1-r, -r*r, r*(1-r), -(1-r)**2]
    for a in ((1-z)/n**2, (n-e)/n**2):
        values.extend([-a, 1-a])
    values.extend([bound/n**4, bound/n**4-1])
    if case.startswith("mv"):
        values.extend([n-223*e/200+F(CASES[case][1][0], 40000), -2*n**2, n**3])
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
        if case.startswith("mv"):
            row.extend(prices.get(rect+6, 0)*orbit[tag, 0] for tag in ("mass", "cell", "pair11"))
        yield row


def replay(case, args, groups, inverse):
    offset, es, zs = args
    nodes = []
    signed = range(852*len(zs)+204, 878*len(zs)+204)
    for file in sorted(HERE.glob(case+"-*.json")):
        for x, pairs in json.loads(file.read_bytes()):
            require(len(dict(pairs)) == len(pairs))
            for a, v in pairs:
                require(type(a) is type(v) is int and 0 <= a < signed.stop+6+(case.startswith("mv")))
                require(v > 0 or (a in signed and v < 0))
            nodes.append((F(x), dict(pairs)))
    xs = [x for x, _ in nodes]
    require(xs and xs == sorted(set(xs)))
    if case.startswith("mv"):
        i = int(case[-1])
        require([xs[0], xs[-1]] == LIMITS[i:i+2])
    else:
        require(8*xs[0] == 5 and 3*xs[-1] == 2)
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

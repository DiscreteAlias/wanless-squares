"""Replay by labeled samples and polynomial interpolation, without verify.py."""
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb, lcm
from pathlib import Path


def require(condition):
    if not condition:
        raise ArithmeticError('invalid certificate')


def read(name):
    return json.loads(Path(__file__).with_name(name+'.json').read_bytes())


def positions(mask):
    return [divmod(a, 4) for a in range(16) if mask >> a & 1]  # column, row


@lru_cache(None)
def canonical(cols):
    return min(tuple(sorted(sum(2**p[i] for i in range(4) if c >> i & 1)
                            for c in cols)) for p in permutations(range(4)))


def frequencies():
    """For each orbit accumulate event counts from its labeled words, one at a time."""
    tests = read('tests')
    patterns = defaultdict(list)

    def register(w, h, p, kind, index, draws):
        require(0 <= p < 65536 and all(i < h and j < w for j, i in positions(p)))
        patterns[w, h, p].append((kind, index, draws))

    for index, (h, w, p, a, b) in enumerate(tests['deg']):
        require(0 < a < 65536 and 0 <= b < 65536)
        (j, i), = positions(a)
        require(i < h and j == w and h <= 4)
        if b:
            (l, k), = positions(b)
            require((l == j+1 and k < h) or (k == h and l < w))
        register(w, h, p, 'pair' if b else 'single', index, (a, b))
    for index, (p, i, j) in enumerate(tests['cap']):
        require(i in range(3) and j in range(3))
        register(3, 3, p, 'walk', index, (32768 + 2**(12+i) + 2**(4*j+3),))
    for index, p in enumerate(tests['edge']):
        register(3, 3, p, 'total', index, (32768,))
    for index, p in enumerate(tests['rect']):
        register(2, 2, p, 'cycle', index, (52224,))
    require([len(tests[k]) for k in ('deg', 'cap', 'edge', 'rect')] == [426, 102, 26, 6])
    by_orbit = defaultdict(Counter)
    for word in range(2**16):
        cols = [word >> (4*j) & 15 for j in range(4)]
        rows = [sum(2**j for j, c in enumerate(cols) if c >> i & 1) for i in range(4)]
        key = min(canonical(tuple(sorted(cols))), canonical(tuple(sorted(rows))))
        counts = by_orbit[key]
        counts['mass', 0] += 1
        # Additional unconditional observables for the coupled comparisons.
        counts['cell', 0] += cols[0] & 1
        counts['pair11', 0] += cols[0] & cols[1] & 1
        if cols[0] & cols[1] & 3 == 3:
            counts['trace', 0] += 1
        for w, h in ((3, 4), (2, 4), (3, 3), (2, 2)):
            p = sum((cols[j] % 2**h)*16**j for j in range(w))
            for kind, idx, draws in patterns[w, h, p]:
                # Products of the two degree differences depend only on the sum of the bits.
                hits = sum(int(bool(word & a)) for a in draws)
                if kind not in ('pair', 'single'):
                    hits = int(word & draws[0] == draws[0])
                counts[kind, hits, idx] += 1
    require(len(by_orbit) == 192 and sum(c['mass', 0] for c in by_orbit.values()) == 65536)
    return list(by_orbit.values())


def integerize(row):
    m = lcm(*(v.denominator for v in row))
    return m, [int(m*v) for v in row]


def interpolation():
    # Recover degree-nine Bernstein coefficients from ten exact values.
    table = []
    for i in range(10):
        s = F(i, 9)
        table.append([comb(9, k)*s**k*(1-s)**(9-k) for k in range(10)]
                     + [F(i == k) for k in range(10)])
    for j in range(10):
        pivot = table[j][j]
        table[j] = [v/pivot for v in table[j]]
        for i in range(10):
            if i != j:
                mult = table[i][j]
                table[i] = [u-mult*v for u, v in zip(table[i], table[j])]
    return [integerize(row[10:]) for row in table]


def values(x, offset, e, z, cost):
    n = offset+x
    if x < F(1, 2):
        t = 1-2*x
        lower = 2*x**4+(x-t/2)*t**3
    else:
        lower = x**4+(1-x)**4+(2*x-1)**4
    b = offset+lower-cost
    # Unconditional target and observable, followed by each possible event value.
    u = 1/n
    basis = [b, -n**4, -u, 1-u, -u*u, u*(1-u), -(1-u)**2]
    for cap in [(1-z)/n**2, (n-e)/n**2]:
        basis.extend([-cap, 1-cap])
    basis.extend([b/n**4, b/n**4-1])
    return integerize([n**4*v for v in basis])


def measurements(groups, weight, i, j, nz):
    start = 426*(i+2*j)
    path = 426*2*nz
    fresh = path+204
    last = fresh+26*nz
    layout = {'single': (2, start), 'pair': (4, start), 'walk': (7, path+102*i),
              'total': (9, fresh+26*j), 'cycle': (11, last)}
    out = []
    for group in groups:
        mass = group['mass', 0]
        row = [mass*10**9, group['trace', 0]*10**9]+[0]*11
        for key, mult in group.items():
            if len(key) == 3:
                kind, hits, t = key
                k, start = layout[kind]
                row[k+hits] += weight.get(start+t, 0)*mult
        out.append(row)
    return out


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


def evaluate(left, right, a, b, offset, e, z, cost, inverse):
    points = [values(left+(right-left)*k/9, offset, e, z, cost) for k in range(10)]
    scale = lcm(*(m for m, _ in points))
    factors = [scale//m for m, _ in points]
    minimum = 10**20
    for first, second in zip(a, b):
        values_at = [(dot(t, first)*(9-k)+dot(t, second)*k)*factors[k]
                     for k, (_, t) in enumerate(points)]
        for den, coeffs in inverse:
            v = dot(coeffs, values_at)
            require(v > 0)
            minimum = min(minimum, v*10**12//(9*den*first[0]*scale))
    return minimum


def replay(name, x0, x1, e0, e1, groups, inverse):
    grid = read(name)
    zs = {'high': [105], 'middle': [0, 105]}.get(name, [0])
    corners = len(zs)
    offset = 2 if name == 'high' else 1
    abscissae = [F(a) for a, _ in grid]
    require(abscissae[0]*100 == x0 and abscissae[-1]*100 == x1 and F(1, 2) in abscissae)
    require(all(x < y for x, y in zip(abscissae, abscissae[1:])))
    signed = range(852*corners+204, 878*corners+204)
    for _, raw in grid:
        require(len(dict(raw)) == len(raw))
        for k, v in raw:
            require(type(k) is type(v) is int and 0 <= k < signed.stop+6)
            require(k in signed or v >= 0)
    best = 10**20
    for i, e in enumerate([F(e0, 1000), F(e1, 1000)]):
        for j, z0 in enumerate(zs):
            z = F(z0, 1000)
            if name == 'high':
                cost = e/4
            elif name == 'middle':
                cost = 221*e*z/100
            else:
                cost = e**2*(6+16*e)/3
            a = None
            for right, raw in grid:
                b = measurements(groups, dict(raw), i, j, corners)
                if a is not None:
                    best = min(best, evaluate(left, F(right), a, b, offset, e, z, cost, inverse))
                left, a = F(right), b
    return best


if __name__ == '__main__':
    groups, inverse = frequencies(), interpolation()
    for box, answer in [(('high', 45, 51, 0, 395), 17608270561),
                        (('middle', 45, 51, 30, 395), 247640630),
                        (('near', 45, 50, 6, 30), 341160211),
                        (('early', 50, 51, 6, 10), 19567392),
                        (('late', 50, 51, 10, 30), 147908341)]:
        result = replay(*box, groups, inverse)
        print(box[0], 'interpolated floor in 1e-12 units', result)
        require(result == answer)

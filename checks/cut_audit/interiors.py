"""Evaluate interpolated weights and tests directly at interior parameters."""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:
    raise RuntimeError('Assertions required')
sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthogonal import columns, event, orbits, score, size
root = Path(__file__).resolve().parents[2] / 'intervals' / 'coupled'
single = event(1, 1)
pair = event(17, 17)
hits = [((o & single).bit_count(), (o & pair).bit_count()) for _, o in orbits]

def blend(a, b, r):
    return a * (1 - r) + b * r

def check_point(name, grid, case, child):
    """Use a strict interior point of a middle segment of the chosen grid.

    Affinely interpolate weights, then evaluate each event at the resulting
    parameters. Omitting the extra moment test must break these particular
    weights in each of the three move cases and the lower child case.
    """
    a, b = grid[(len(grid) - 1) // 2:(len(grid) - 1) // 2 + 2]
    r = Q(2, 7)
    t = Q(5, 13)
    s = Q(3, 11)
    x = blend(a[0], b[0], r)

    def weight(i):
        return blend(a[1].get(i, 0), b[1].get(i, 0), r) / 10 ** 10
    if child:
        nz = 1
        n = 3 - x
        h = x * Q(4, 25)
        j = ['lower', 'ramp', 'lowcap', 'hic', 'last'].index(name)
        lo, hi = [0, h, h + Q(14, 1000), h + Q(27, 1000), h + Q(42, 1000), Q(1, 8)][j:j + 2]
        e = z = blend(lo, hi, t)
        bound = 2 + (1 - x) ** 4 + 2 * x ** 4 - blend(2 * lo ** 2 * (1 + lo), 2 * hi ** 2 * (1 + hi), t)
    else:
        nz = 2 if name in {'top', 'broad'} else 1
        lo, hi = map(lambda k: Q(k, 1000), dict(top=(0, 380), broad=(40, 380), move=(6, 21), tail=(21, 40))[name])
        e = blend(lo, hi, t)
        z = blend(Q(85, 1000), Q(108, 1000), s) if name == 'top' else Q(85, 1000) * s if name == 'broad' else 0
        q = 2 if name == 'top' else 1
        n = q + x
        v = 1 - 2 * x
        bonus = [v ** 4 + 2 * (x - v) ** 4, 2 * v ** 4 + (x - 2 * v) ** 4, 3 * v ** 4][case]

        def P(u):
            return 2 * u ** 2 + Q(8, 3) * u ** 3
        bound = q + 2 * x ** 4 + bonus - (Q('1.70') * z * e if nz == 2 else blend(P(lo), P(hi), t))
    result = [mass * bound - trace * n ** 4 for mass, trace in zip(size, score)]
    prices = []
    for i in range(426):
        corners = [blend(weight(i + 852 * j), weight(i + 852 * j + 426), t) for j in range(nz)]
        prices.append(blend(*corners, s) if nz == 2 else corners[0])
    start = 852 * nz
    for i in range(102):
        prices.append(weight(start + i) if child else blend(weight(start + i), weight(start + i + 102), t))
    start += 102 if child else 204
    for i in range(26):
        prices.append(weight(start + i) if nz == 1 else blend(weight(start + i), weight(start + i + 26), s))
    start += 26 * nz
    prices.extend((weight(start + i) for i in range(6)))
    for wgt, (kind, data) in zip(prices, columns):
        if not wgt:
            continue
        for i, h, y, *tail in data:
            if kind == 's':
                test = h / n - y
            if kind == 'p':
                test = h / n ** 2 - y / n + tail[0]
            if kind == 'k':
                test = h * (1 - z) / n ** 2 - y
            if kind == 'e':
                test = h * (n - e) / n ** 2 - y
            if kind == 'r':
                test = y - h * bound / n ** 4
            result[i] -= wgt * test
    if name in ('lower', 'move'):
        omitted = min(result)
        assert omitted < 0, ('Expected loss of strictness', name, case)
        wgt = weight(start + 6)
        for i, (cell, pair11) in enumerate(hits):
            m2 = size[i] * n - 2 * cell * n ** 2 + pair11 * n ** 3
            if name == 'move':
                test = size[i] * (Q('1.15') * e - Q('.003')) - m2
            if name == 'lower':
                test = n ** 4 * score[i] - size[i] * (n - (2 * n + Q('4.25')) * e - Q('.002')) - 2 * m2
            result[i] -= wgt * test
    k = min((n ** 4 * r / m for m, r in zip(size, result)))
    assert k > 0, (name, case, k)
    print(name, case, '192 strictly positive orbit means')
for k, name in enumerate(('top', 'broad', 'tail', 'move', 'lower', 'ramp', 'lowcap', 'hic', 'last')):
    grid = [(Q(x), dict(pairs)) for file in sorted(root.glob(name + '-*.json')) for x, pairs in json.loads(file.read_bytes())]
    if k >= 4:
        check_point(name, grid, 0, True)
    else:
        for i, (l, h) in enumerate([(Q(1, 3), Q(3, 8)), (Q(2, 5), Q(3, 7)), (Q(3, 7), Q(9, 20))]):
            check_point(name, [a for a in grid if l <= a[0] <= h], i, False)

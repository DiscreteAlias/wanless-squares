"""Exact certificates for the small cut near one half. See docs/half-cut.md."""
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 10**9
HALF = Q(1, 2)
LO, HI = Q(45, 100), Q(51, 100)
# side offset, x endpoints, deficiency endpoints, kernel parameters
BOXES = {
    'high': (2, LO, HI, (0, Q('.395')), (Q('.105'),)),
    'middle': (1, LO, HI, (Q('.03'), Q('.395')), (0, Q('.105'))),
    'near': (1, LO, HALF, (Q('.006'), Q('.03')), (0,)),
    'early': (1, HALF, HI, (Q('.006'), Q('.01')), (0,)),
    'late': (1, HALF, HI, (Q('.01'), Q('.03')), (0,)),
}


def check(cond, why):
    if not cond:
        raise ValueError(why)


def data(key):
    return json.loads((ROOT / (key + '.json')).read_text(encoding='ascii'))


def bit(i, j):
    return 1 << (i + 4*j)


def classify():
    """Generate every labeled word from the least in its orbit."""
    index = [-1]*65536
    n = 0
    orders = list(permutations(range(4)))
    for word in range(65536):
        if index[word] >= 0:
            continue
        ones = [(i, j) for i, j in product(range(4), repeat=2) if word & bit(i, j)]
        for r, c in product(orders, repeat=2):
            a = sum(bit(r[i], c[j]) for i, j in ones)
            b = sum(bit(c[j], r[i]) for i, j in ones)
            index[a] = index[b] = n
        n += 1
    check(n == 192 and min(index) == 0, 'orbits')
    return index


def columns():
    ids = classify()

    def count(h, w, pattern, need=0):
        # Prescribed rectangle, then forced ones outside it.
        mask = sum(bit(i, j) for i in range(h) for j in range(w))
        check(type(pattern) is int and pattern & mask == pattern, 'bad pattern')
        check(need & mask == 0, 'overlap')
        free = 65535 ^ mask ^ need
        s, a = free, Counter()
        while True:
            a[ids[pattern | need | s]] += 1
            if not s:
                return a
            s = (s-1) & free

    tabs = data('tests')
    degrees, caps, edges, rects = [], [], [], []
    for h, w, p, a, b in tabs['deg']:
        check(all(type(row) is int for row in (h, w, a, b)), 'integer masks')
        check((h, w) in [(4, 3), (4, 2), (3, 3)], 'old rectangle')
        check(a in [bit(i, w) for i in range(h)], 'first draw')
        valid = {(4, 3): [0], (4, 2): [bit(i, 3) for i in range(4)],
                 (3, 3): [bit(3, j) for j in range(3)]}
        check(b in valid[h, w], 'second draw')
        old = count(h, w, p)
        minus = Counter()
        minus.subtract(count(h, w, p, a))
        if b:
            minus.subtract(count(h, w, p, b))
            degrees.append((count(h, w, p, a | b), minus, old))
        else:
            degrees.append((minus, old, {}))
    for p, i, j in tabs['cap']:
        check(type(i) is type(j) is int and 0 <= i < 3 and 0 <= j < 3, 'cap')
        walk = bit(i, 3) | bit(3, j) | bit(3, 3)
        caps.append((count(3, 3, p), count(3, 3, p, walk)))
    for p in tabs['edge']:
        edges.append((count(3, 3, p), count(3, 3, p, bit(3, 3))))
    for p in tabs['rect']:
        rects.append((count(2, 2, p), count(2, 2, p, 0xcc00)))
    check(list(map(len, (degrees, caps, edges, rects))) == [426, 102, 26, 6], 'tests')
    return count(0, 0, 0), count(0, 0, 0, 0x33), (degrees, caps, edges, rects)


def homogeneous(factors):
    """Coefficients in (u,v) with u+v=1, raised to homogeneous degree eight."""
    poly = [1]
    for a, b in factors + [(1, 1)]*(8-len(factors)):
        poly = [a*k + b*j for k, j in zip(poly+[0], [0]+poly)]
    check(len(poly) == 9, 'degree')
    return poly


def scalars(key, offset, left, right, e, z):
    n = (offset+left, offset+right)
    x, y = (left, right), (1-left, 1-right)
    if right <= HALF:
        t = (1-2*left, 1-2*right)
        terms = [(2, [x]*4), (1, [x]+[t]*3), (-HALF, [t]*4)]
    else:
        check(left >= HALF, 'missing half')
        t = (2*left-1, 2*right-1)
        terms = [(1, [x]*4), (1, [y]*4), (1, [t]*4)]
    cost = {'high': e*Q(1, 4), 'middle': Q('2.21')*z*e}.get(
        key, 2*e**2+Q(16, 3)*e**3)
    terms.append((offset-cost, []))

    def target(k):
        return [sum(c*m for c, m in zip((v for v, _ in terms), row))
                for row in zip(*(homogeneous(f+[n]*k) for _, f in terms))]

    def power(k, scale=1):
        return [scale*v for v in homogeneous([n]*k)]

    # N^4 (B - F - R), in the order one, square, degree, cap, edge, rectangle.
    polynomials = [target(4), power(8, -1), power(4, -1), power(3, -1), power(2, -1),
                   power(2, z-1), power(4),
                   [-a+e*b for a, b in zip(power(3), power(2))], power(4),
                   target(0), power(4, -1)]
    den = lcm(*(v.denominator for a in polynomials for v in a))
    return den, [[int(x*den) for x in row] for row in zip(*polynomials)]


def expand(w, tables, i, j, nz):
    # Degree coefficients vary with both corners. The other three blocks are shared.
    offsets = (426*(2*j+i), 852*nz+102*i, 852*nz+204+26*j, 852*nz+204+26*nz)
    arrays = []
    for block, start in zip(tables, offsets):
        for group in zip(*block):
            values = [0]*192
            for a, column in enumerate(group, start):
                if a in w:
                    for row, count in column.items():
                        values[row] += w[a]*count
            arrays.append(values)
    return list(zip(*arrays))


def verify(key, one, square, tables):
    offset, lo, hi, es, zs = BOXES[key]
    nz = len(zs)
    start = (852*nz+204)
    stop = start+26*nz
    nodes = []
    for ratio, sparse in data(key):
        w = {}
        for a, val in sparse:
            check(type(a) is type(val) is int and 0 <= a < stop+6 and a not in w, 'index')
            check(val > 0 or (start <= a < stop and val < 0), 'sign')
            w[a] = val
        nodes.append((Q(ratio), w))
    xs = [x for x, _ in nodes]
    check(xs == sorted(set(xs)) and (xs[0], xs[-1]) == (lo, hi) and HALF in xs, 'domain')
    count, floor = 0, 10**20
    for (j, z), (i, e) in product(enumerate(zs), enumerate(es)):
        prev = None
        for x, w in nodes:
            now = expand(w, tables, i, j, nz)
            if prev is not None:
                den, polys = scalars(key, offset, last, x, e, z)
                zero = [0]*11
                for k, (a, b) in enumerate(zip(polys+[zero], [zero]+polys)):
                    for row in range(192):
                        mass = one[row]
                        raw = UNIT*((a[0]+b[0])*mass+(a[1]+b[1])*square[row])
                        raw += sum(t*v for t, v in zip(a[2:], prev[row]))
                        raw += sum(t*v for t, v in zip(b[2:], now[row]))
                        check(raw > 0, (key, last, x, e, z, row, k))
                        floor = min(floor, raw*10**12//(den*UNIT*mass*comb(9, k)))
                        count += 1
            prev, last = now, x
    print(key, len(nodes)-1, 'segments,', count, 'coefficients, floor in 1e-12 units', floor)
    return count


if __name__ == '__main__':
    args = columns()
    total = sum(verify(name, *args) for name in BOXES)
    print('All', total, 'Bernstein coefficients strictly positive.')

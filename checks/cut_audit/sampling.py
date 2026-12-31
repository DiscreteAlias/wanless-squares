"""Independent exact replay of the ten comparisons through three fifths.

Only the JSON test definitions and witnesses are shared. Use adjacent swaps
to generate orbits and score actual outcomes for every labeled word. Expand
the signed residual directly as products of linear endpoint pairs, with
integer numerators throughout the coefficient check.
"""
import argparse
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required")

SCALE = 10**10
CHILD = ("whole", "first", "second", "third", "fourth")
# Endpoints of deficiency and kernel parameter, in thousandths.
PARENT = {
    "top": ((0, 442), (125,)),
    "broad": ((80, 442), (0, 125)),
    "middle": ((40, 80), (0,)),
    "tail": ((13, 40), (0,)),
    "move": ((4, 13), (0,)),
}
# Segments and floor of 10^12 times the minimum orbit coefficient.
EXPECTED = {
    "whole": (161, 434461498), "first": (41, 607973707),
    "second": (36, 123904803), "third": (43, 337697633),
    "fourth": (64, 1039894969), "top": (52, 808719757),
    "broad": (19, 555160807), "middle": (11, 2694966567),
    "tail": (32, 251215358), "move": (47, 111516604),
}


def bit(i, j):
    return 1 << (i + 4*j)


def rectangle(h, w):
    return sum(bit(i, j) for i in range(h) for j in range(w))


def orbits():
    """Connected components for six adjacent swaps and transposition."""
    def exchange(x, mask, d):
        y = (x ^ (x >> d)) & mask
        return x ^ y ^ (y << d)

    unused = set(range(1 << 16))
    while unused:
        words = [unused.pop()]
        for x in words:  # Iteration visits appended words too.
            t = sum(bit(j, i) for i, j in product(range(4), repeat=2) if x & bit(i, j))
            rows = [exchange(x, 0x1111 << i, 1) for i in range(3)]
            cols = [exchange(x, 0x000f << (4*i), 4) for i in range(3)]
            for y in (t, *rows, *cols):
                if y in unused:
                    unused.remove(y)
                    words.append(y)
        assert 1152 % len(words) == 0
        yield words


def observables(path):
    """Validate each conditional test and specify its outcome slots.

    Slots 0,1 are for the orbit mass and trace event. The degree tests use
    slots 2,3 for one draw, 4,5,6 for two draws, ordered by number of hits.
    Each other conditional test uses a pair of slots for false and true.
    """
    data = json.loads(path.read_bytes())
    keys = ("deg", "cap", "edge", "rect")
    assert set(data) == set(keys)
    assert [len(data[k]) for k in keys] == [426, 102, 26, 6]
    shapes = Counter()
    for h, w, p, a, b in data["deg"]:
        assert all(type(x) is int for x in (h, w, p, a, b))
        assert (h, w) in [(4, 3), (4, 2), (3, 3)]
        shapes[h, w] += 1
        assert p & rectangle(h, w) == p
        assert a in [bit(i, w) for i in range(h)]
        if h == 3:
            assert b in [bit(3, j) for j in range(3)]
        elif w == 2:
            assert b in [bit(i, 3) for i in range(4)]
        else:
            assert b == 0
        yield rectangle(h, w), p, a, b, 4 if b else 2
    assert shapes == {(4, 3): 220, (4, 2): 104, (3, 3): 102}

    for p, i, j in data["cap"]:
        assert all(type(x) is int for x in (p, i, j))
        assert p & rectangle(3, 3) == p and 0 <= i < 3 and 0 <= j < 3
        yield rectangle(3, 3), p, bit(i, 3) | bit(3, j) | bit(3, 3), None, 7
    for p in data["edge"]:
        assert type(p) is int and p & rectangle(3, 3) == p
        yield rectangle(3, 3), p, bit(3, 3), None, 9
    for p in data["rect"]:
        assert type(p) is int and p & rectangle(2, 2) == p
        fresh = sum(bit(i, j) for i, j in product((2, 3), repeat=2))
        yield rectangle(2, 2), p, fresh, None, 11


def counts(path):
    tests = list(observables(path))
    events = [[] for _ in tests]
    base = []
    trace = rectangle(2, 2)
    for r, words in enumerate(orbits()):
        # Slots 13,14,15 for move are the events U00=0, U00=1 and U01=0,
        # and U00=U01=1. Distinct fresh draws may represent the same line.
        h = Counter(0 if not x & bit(0, 0) else 1 + int(bool(x & bit(0, 1)))
                    for x in words)
        base.append((len(words), sum(x & trace == trace for x in words), h[0], h[1], h[2]))
        for idx, (old, p, a, b, start) in enumerate(tests):
            values = Counter()
            for x in words:
                if x & old == p:
                    if b is None:
                        outcome = int(x & a == a)
                    else:
                        outcome = int(bool(x & a)) + int(bool(x & b))
                    values[start + outcome] += 1
            events[idx].extend((r, slot, n) for slot, n in values.items())
    assert len(base) == 192 and sum(row[0] for row in base) == 65536
    assert len(events) == 560
    for hits, (old, *_) in zip(events, tests):
        assert sum(n for _, _, n in hits) == 1 << (16 - old.bit_count())
    return base, events


def load(folder, key):
    ne = 1 if key == "whole" else 2
    nz = 2 if key == "broad" else 1
    kernel = 426 * ne * nz
    edge = kernel + 102 * (1 if key in CHILD else ne)
    rect = edge + 26 * nz
    end = rect + 6 + (key == "move")
    knots = []
    count = negative = 0
    for path in sorted(folder.glob(key + "-*.json")):
        for raw, rows in json.loads(path.read_bytes()):
            assert type(raw) is str
            x = Q(raw)
            assert not knots or knots[-1][0] < x
            coefs = [0] * end
            for idx, v in rows:
                assert type(v) is type(idx) is int and 0 <= idx < end
                assert coefs[idx] == 0 and (v > 0 or (v < 0 and edge <= idx < rect))
                coefs[idx] = v
                count += 1
                negative += v < 0
            knots.append((x, coefs))
    assert knots
    xs = [x for x, _ in knots]
    if key in CHILD:
        assert xs[0] == Q(1, 22) and xs[-1] == Q(1, 3)
        assert {Q(9, 70), Q(23, 100)} <= set(xs)
    else:
        assert xs[0] == Q(51, 100) and xs[-1] == Q(3, 5)

    # Kernel weights never vary with z and edge weights never vary with e.
    # For the child e=z, both blocks are shared. Rectangle and move weights
    # are shared, so the residual for the chord is separately affine.
    grids = {}
    for i, j in product(range(ne), range(nz)):
        d = 426 * (i + j*ne)
        k = kernel + (0 if key in CHILD else 102*i)
        t = edge + 26*j
        grid = []
        for x, w in knots:
            selected = w[d:d+426] + w[k:k+102] + w[t:t+26] + w[rect:rect+6]
            assert len(selected) == 560
            grid.append((x, selected, w[rect+6] if key == "move" else 0))
        grids[i, j] = grid
    return grids, len(xs) - 1, count, negative


def endpoints(key, x, i, j):
    if key in CHILD:
        h = min(61*x/100, Q(27, 1000) + 2*x/5, Q(119, 1000))
        a = 31*x/100
        cuts = [7*x/50, 9*x/40, a, (a+h)/2, h]
        assert all(l < r for l, r in zip(cuts, cuts[1:])) and 0 < cuts[0] < h < Q(1, 8)
        if key == "whole":
            n, e, z = 3-x, Q(0), h
        else:
            n = 2-x
            e = z = cuts[CHILD.index(key) - 1 + i]
    else:
        n = 2+x if key == "top" else 1+x
        e = Q(PARENT[key][0][i], 1000)
        z = Q(PARENT[key][1][j], 1000)
    assert n > 1 and 0 <= e < n and 0 <= z <= 1
    return Q(1), n, n-1, 1-z, n-e, n-9*e/8+Q(1, 500), e, z, 1-x, x, 2*x-1


def factors(key, left, right, i, j):
    """Degree-eight scalar factors of N^4(B-F-R) for the 16 outcome slots.

    If s is the segment coordinate, an endpoint pair (a,b) represents
    a(1-s)+bs. All pairs are scaled by L. Multiplying by the constant pair
    (L,L) raises the degree without changing the function after rescaling.
    """
    pairs = list(zip(endpoints(key, left, i, j), endpoints(key, right, i, j)))
    L = lcm(*(a.denominator for pair in pairs for a in pair))
    one, n, d, k, g, c, e, z, y, x, t = [(int(a*L), int(b*L)) for a, b in pairs]

    def times(*args):
        assert len(args) <= 8
        co = [1]
        for a, b in args + (one,)*(8-len(args)):
            co = [a*u + b*v for u, v in zip(co + [0], [0] + co)]
        return co

    def linear(*terms):
        return [sum(weight*v for (weight, _), v in zip(terms, row))
                for row in zip(*(p for _, p in terms))]

    def power(m):
        return times(*([n]*m))

    def target(m):
        # 4 N^m B at a parameter corner. The quadratic and chord agree here.
        nn = [n]*m
        fee = z if key in ("broad", "top") else e
        terms = [(8 if key in ("whole", "top") else 4, times(*nn)),
                 (4, times(*nn, y, y, y, y)), (-7, times(*nn, e, fee))]
        if key in CHILD:
            terms.append((8, times(*nn, x, x, x, x)))
        else:
            terms.extend([(4, times(*nn, x, x, x, x)), (8, times(*nn, t, t, t, t))])
        return linear(*terms)

    # A hit in a degree test changes 1-N*U from 1 to -(N-1).
    out = [target(4), linear((-4, power(8))),
           linear((-4, power(3))), linear((4, times(n, n, n, d))),
           linear((-4, power(2))), linear((4, times(n, n, d))),
           linear((-4, times(n, n, d, d)))]
    for cap in (k, g):
        a = times(n, n, cap)
        out.extend([linear((-4, a)), linear((-4, a), (4, power(4)))])
    out.extend([target(0), linear((1, target(0)), (-4, power(4)))])
    # The move observable is N - 2N^2 U00 + N^3 U00 U01 minus 9e/8 - 1/500.
    a = times(n, n, n, n, c)
    out.extend([linear((4, a)), linear((4, a), (-8, power(6))),
                linear((4, a), (-8, power(6)), (4, power(7)))])
    assert len(out) == 16 and all(len(p) == 9 for p in out)
    return list(zip(*out)), 4 * L**8


def check(folder, key, base, events):
    grids, segments, count, negative = load(folder, key)
    best = None
    total = 0
    for (i, j), grid in grids.items():
        prev = None
        for x, weights, m in grid:
            cur = [[a*SCALE, b*SCALE] + [0]*11 + [m*c, m*d, m*e]
                   for a, b, c, d, e in base]
            for v, hits in zip(weights, events):
                if v:
                    for r, k, n in hits:
                        cur[r][k] += v*n
            if prev is not None:
                arr, den = factors(key, old, x, i, j)
                zero = (0,)*16
                # Multiply each degree-eight factor by the linear weights.
                # Divide by C(9,h) to obtain the degree-nine Bernstein coefficient.
                for h, (p, q) in enumerate(zip(arr + [zero], [zero] + arr)):
                    scale = den * comb(9, h) * SCALE
                    for r, (a, b) in enumerate(zip(prev, cur)):
                        val = sum(u*v for u, v in zip(a, p)) + sum(u*v for u, v in zip(b, q))
                        assert val > 0, (key, i, j, old, x, h, r, val)
                        total += 1
                        score = 10**12 * val // (scale * base[r][0])
                        best = score if best is None else min(best, score)
            old, prev = x, cur
    assert total == segments * len(grids) * 192 * 10
    assert (segments, best) == EXPECTED[key], (key, segments, best)
    print(key, segments, "segments,", total, "strictly positive coefficients, floor", best, flush=True)
    return segments, segments * len(grids), count, negative, total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intervals", type=Path, default=Path(__file__).resolve().parents[2]/"intervals",
                        help="path to the repository's intervals directory")
    root = parser.parse_args().intervals
    args = counts(root / "half-cut" / "tests.json")
    totals = [check(root / "quotient-two", key, *args) for key in (*CHILD, *PARENT)]
    result = tuple(map(sum, zip(*totals)))
    assert result == (506, 889, 91965, 3560, 1706880), result
    print("Segments, corner segments, weights, negative edge weights, positive coefficients", result)


if __name__ == "__main__":
    main()

"""Symbolic multihomogeneous checker using integer numerators and explicit degree records."""
from itertools import product
from collections import Counter
from fractions import Fraction as Q
from math import comb, lcm
if not __debug__:
    raise RuntimeError('Assertions required')

class Pol:
    """Coefficients of products of homogeneous powers in three pairs of variables."""

    def __init__(self, degree=(0, 0, 0), nums=None, den=1):
        self.d = degree
        self.n = nums
        self.den = den

    def __neg__(self):
        return Pol(self.d, {i: -v for i, v in self.n.items()}, self.den)

    def __sub__(self, o):
        return self + -o

    def __rsub__(self, o):
        return -self + o

    def raise_to(self, degree):
        if self.d == degree:
            return self
        a, b, c = (y - x for x, y in zip(self.d, degree))
        assert min(a, b, c) >= 0
        nums = {(i, j, k): comb(a, i) * comb(b, j) * comb(c, k) for i, j, k in product(range(a + 1), range(b + 1), range(c + 1))}
        return self * Pol((a, b, c), nums)

    def __add__(self, o):
        o = poly(o)
        deg = tuple(map(max, zip(self.d, o.d)))
        a, b = (self.raise_to(deg), o.raise_to(deg))
        den = lcm(a.den, b.den)
        nums = {i: v * (den // a.den) for i, v in a.n.items()}
        for i, v in b.n.items():
            nums[i] = nums.get(i, 0) + v * (den // b.den)
        return Pol(deg, nums, den)
    __radd__ = __add__

    def __mul__(self, o):
        o = poly(o)
        deg = tuple((x + y for x, y in zip(self.d, o.d)))
        nums = {}
        for (i, j, k), v in self.n.items():
            for (p, q, r), w in o.n.items():
                idx = (i + p, j + q, k + r)
                nums[idx] = nums.get(idx, 0) + v * w
        return Pol(deg, nums, self.den * o.den)
    __rmul__ = __mul__

def poly(o):
    return o if isinstance(o, Pol) else Pol(nums={(0, 0, 0): o.numerator}, den=o.denominator)

def axis(i):
    key = tuple((int(i == j) for j in range(3)))
    return Pol(key, {key: 1})
u, v, w = map(axis, range(3))
D = (3, 3, 5)

def split(nums, ax):
    """Bisect one coordinate by homogeneous substitution, omitting a positive scale."""
    left, right = (Counter(), Counter())
    n = D[ax]
    for p, z in nums.items():
        i = p[ax]
        for j in range(n + 1):
            q = p[:ax] + (j,) + p[ax + 1:]
            if i <= j:
                left[q] += z * comb(n - i, j - i) * 2 ** (n - j)
            if i >= j:
                right[q] += z * comb(i, j) * 2 ** j
    return (left, right)

def cover(a, b, seq, depth=0):
    if min(a.values()) >= 0 or min(b.values()) >= 0:
        return Counter([depth])
    assert depth < 24
    ax = seq[depth % 3]
    (l, r), (L, R) = (split(a, ax), split(b, ax))
    return cover(l, L, seq, depth + 1) + cover(r, R, seq, depth + 1)

def candidate(cap, rate):
    t = w * cap
    knots = [0, t, Q(2, 5), Q(1, 2), Q(2, 3), 1]

    def branches(i, j, a, b, used):
        if not used:
            return [0]
        m = t if j == 0 else b
        if i <= 1 and j <= 2:
            return [Q(3, 2) * a + m * (1 - Q(5, 2) * a) - a * b, Q(1, 2) - Q(1, 4) * a]
        if i <= 3:
            return [Q(1, 2) * a + m * (1 - Q(3, 2) * a)]
        return [1 - a]
    for r, s, i, j in product(range(2), range(2), range(5), range(5)):
        a = (1 - u) * knots[i] + u * knots[i + 1]
        b = (1 - v) * knots[j] + v * knots[j + 1]
        ca = 1 if i < 3 else 1 - a
        cb = 1 if j < 3 else 1 - b
        for x, y in product(branches(i, j, a, b, r), branches(j, i, b, a, s)):
            total = 2 - 2 * a - 2 * b + 4 * a * b
            total += 2 * r * ca * (x - 2 * t) + 2 * s * cb * (y - 2 * t) + 2 * r * s * a * b * (ca + cb)
            total -= (2 - (2 + rate) * t) * (r + s - 1)
            total = a * b * total + Q(11, 40) * t * (t * (a + b) - 2 * a * b)
            pair = [(total - q * a * b).raise_to(D) for q in (t, a * b)]
            assert all((f.den > 0 and len(f.n) <= 96 for f in pair))
            yield (r, s, i, j, pair)

def main():
    for cap, rate, expected in [(Q(27, 250), Q(17, 10), (201, 173)), (Q(1, 8), Q(7, 4), (160, 148))]:
        counts = Counter()
        totals = Counter()
        for r, s, i, j, forms in candidate(cap, rate):
            counts[r, s] += 1
            for seq in [(2, 1, 0), (0, 1, 2)]:
                histogram = cover(*(f.n for f in forms), seq)
                totals[seq] += sum(histogram.values())
        assert sum(counts.values()) == 128 and len(counts) == 4
        actual = totals[2, 1, 0], totals[0, 1, 2]
        assert actual == expected
        print(cap, rate, "patches by split order", actual)


if __name__ == "__main__":
    main()

"""Check the slope by exact interpolation at fixed degrees 3,3,5."""
from math import comb, lcm
from itertools import product
from fractions import Fraction as F
import numpy as np
if not __debug__:
    raise RuntimeError('Assertions required')

def inv(B):
    n = len(B)
    a = [[F(t) for t in row] + [F(i == j) for j in range(n)] for i, row in enumerate(B)]
    for i in range(n):
        a[i] = [t / a[i][i] for t in a[i]]
        for j in range(n):
            if i == j:
                continue
            a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    r = [row[n:] for row in a]
    den = lcm(*(z.denominator for row in r for z in row))
    return np.array([[int(z * den) for z in row] for row in r], dtype=object)

def make_inv(n):
    M = [[comb(n, j) * i ** j * (n - i) ** (n - j) for j in range(n + 1)] for i in range(n + 1)]
    return inv(M)

def make_half(n):
    L = np.array([[comb(i, j) * 2 ** (n - i) for j in range(n + 1)] for i in range(n + 1)], dtype=object)
    return (L, L[::-1, ::-1])

def apply(array, axis, M):
    return np.moveaxis(np.tensordot(M, array, axes=(1, axis)), 0, axis)
# t lies on a five-step grid. At this scale all piece endpoints are
# multiples of three, so interpolation in either hole degree is exact.
D = 45000
degrees = (3, 3, 5)
nodes = list(product(range(4), range(4), range(6)))
invs = list(map(make_inv, degrees))
halves = list(map(make_half, degrees))

def interval(i, t):
    end = [0, t, 2 * D // 5, D // 2, 2 * D // 3, D]
    return end[i:i + 2]

def coeffs(i, j, si, sj, sign1, sign2, cap, step, scale):
    """Clear ab and use a positive common scale on every coefficient.

    The terms in the cleared scalar have degree at most three in each
    hole degree and total degree at most five before the affine maps.
    The inverse matrices omit positive denominators, preserving signs.
    """

    def pay(a, b, t, meth):
        m = max(t, b)
        if meth == 0:
            return 4 * D * (D - a) - 2 * (2 * D - 5 * a) * (D - m) - 4 * a * b
        if meth == 1:
            return D * (2 * D - a)
        return 4 * D * (D - a) - 2 * max(0, 2 * D - 3 * a) * (D - m)
    arr = np.empty((4, 4, 6), dtype=object)
    for u, v, w in nodes:
        t = w * step
        a0, a1 = interval(i, t)
        b0, b1 = interval(j, t)
        a = (3 - u) * (a0 // 3) + u * (a1 // 3)
        b = (3 - v) * (b0 // 3) + v * (b1 // 3)
        c1 = D if i < 3 else D - a
        c2 = D if j < 3 else D - b
        upper = t * D if cap else a * b
        base = (80 * (D - a) * (D - b) + 80 * a * b - 40 * upper - (si + sj - 1) * (80 * D * D - scale * t * D)) * D
        base += 20 * si * c1 * (pay(a, b, t, sign1) - 8 * t * D + 4 * sj * a * b)
        base += 20 * sj * c2 * (pay(b, a, t, sign2) - 8 * t * D + 4 * si * a * b)
        arr[u, v, w] = a * b * base - 11 * t * D ** 2 * (2 * a * b - t * (a + b))
    for k, M in enumerate(invs):
        arr = apply(arr, k, M)
    return arr

def certify(a, b, dep=0):
    """Use either bound on min(t,ab) separately on each dyadic patch."""
    if a.min() >= 0 or b.min() >= 0:
        return [dep]
    assert dep < 25
    k = dep % 3
    L, R = halves[k]
    return certify(apply(a, k, L), apply(b, k, L), dep + 1) + certify(apply(a, k, R), apply(b, k, R), dep + 1)

def methods(i, j, s):
    return [0, 1] if i < 2 and j < 3 and s else [2]
def check(limit, rate):
    step = D * limit / 5
    scale = 40 * (2 + rate)
    assert step % 3 == 0 and scale.denominator == 1
    step, scale = int(step), int(scale)
    print("Interpolation", limit, rate)
    for si, sj in product([0, 1], repeat=2):
        leaves = []
        n = 0
        for i, j in product(range(5), repeat=2):
            for sign1, sign2 in product(methods(i, j, si), methods(j, i, sj)):
                n += 1
                leaves.extend(certify(*(coeffs(i, j, si, sj, sign1, sign2, cap, step, scale) for cap in [True, False])))
        print((si, sj), n, len(leaves), max(leaves))

check(F(27, 250), F(17, 10))
check(F(1, 8), F(7, 4))

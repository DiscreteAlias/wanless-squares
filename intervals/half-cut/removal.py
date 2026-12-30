"""Tensor Bernstein check of the stronger small-hole slope in docs/half-cut.md."""
from fractions import Fraction as Q
from itertools import product


def bounds(a, b, i, j, t):
    m = t if j == 0 else b
    if i <= 2:
        extra = a/4 if i <= 1 and j <= 1 else 0
        return 1, a+(1-2*a)*m-a*b/2+extra
    if i == 3:
        return 1-a, 1-a-(1-3*a/2)*(1-m)
    return 1-a, 1-a


def gap(i, j, r, s, t, u, v):
    t = t/8
    ends = (0, t, Q(1, 4), Q(1, 2), Q(2, 3), 1)
    a = (1-u)*ends[i]+u*ends[i+1]
    b = (1-v)*ends[j]+v*ends[j+1]
    ca, ab = bounds(a, b, i, j, t)
    cb, ba = bounds(b, a, j, i, t)
    cap = t if min(i, j) >= 3 else a*b
    base = 2*(1-a)*(1-b)+2*a*b-cap
    lhs = base+2*r*ca*(ab-2*t+s*a*b)+2*s*cb*(ba-2*t+r*a*b)
    # Remove a manifest square first. Its middle coefficient may be negative.
    if r == s == 1 and min(i, j) <= 2 and max(i, j) == 4:
        high = a if i == 4 else b
        lhs -= 2*(1-high-t)**2
    return lhs-(2-4*t-2*t*t)*max(0, r+s-1)


def check():
    grid = list(product(range(3), repeat=3))
    count = zeros = 0
    for i, j in product(range(5), repeat=2):
        for r, s in product(range(2), repeat=2):
            # Each degree <= 2. Convert the three axes separately.
            poly = {p: gap(i, j, r, s, *(Q(k, 2) for k in p)) for p in grid}
            for axis in range(3):
                for p in grid:
                    if p[axis] == 1:
                        aa, bb = list(p), list(p)
                        aa[axis], bb[axis] = 0, 2
                        poly[p] = 2*poly[p]-(poly[tuple(aa)]+poly[tuple(bb)])/2
            if min(poly.values()) < 0:
                raise ArithmeticError((i, j, r, s, min(poly.values())))
            count += len(poly)
            zeros += sum(v == 0 for v in poly.values())
    print(count, 'nonnegative removal coefficients including', zeros, 'zeros')


if __name__ == '__main__':
    check()
    t, z, d = Q('.112'), Q('.105'), Q('.385')
    if not (d/Q('3.45') < t < Q(1, 8) and 2*t*(1+t) < Q(1, 4)
            and Q('1.45') > (3+2*t)*d and 2*(1+z) == Q('2.21')):
        raise ArithmeticError('prefix bounds')
    print('Signed prefix constants passed.')

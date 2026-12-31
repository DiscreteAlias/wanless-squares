"""Independent proof of the two-large-component gap by homogeneous forms."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm

if not __debug__:
    raise RuntimeError("Assertions required")


class Form(dict):
    # All sums are homogeneous. The third exponent is the degree minus i+j.
    def __add__(self, other):
        out = Form(self)
        for v, w in other.items():
            out[v] = out.get(v, 0) + w
        return out

    def __sub__(self, other):
        return self+(-1)*other

    def __mul__(self, other):
        if type(other) is int:
            return Form({v: other*w for v, w in self.items()})
        out = Form()
        for (i, j), v in self.items():
            for (k, l), w in other.items():
                z = (i+k, j+l)
                out[z] = out.get(z, 0)+v*w
        return out

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 1
        if n == 1:
            return self
        if n % 2 == 0:
            return (self*self)**(n//2)
        return self*(self**(n-1))


def verify(vertices):
    scale = lcm(*(x.denominator for v in vertices for x in v))

    def var(a, b, c):
        return Form({(1, 0): int(a*scale), (0, 1): int(b*scale), (0, 0): int(c*scale)})

    p, q = [var(*v) for v in zip(*vertices)]
    s = p+q
    one = var(1, 1, 1)
    cube, fourth = one**3, one**4

    def F(x):
        return (one-x)*cube-(one-x)**4

    P, R = 2*one-p, 2*one-q
    denominator = (P*R)**2

    def penalties(x, local, other):
        # Upper bounds from each branch of min(F(x),1/3).
        return [10000*(x*(one-x))*(6*D*local*cube+4*D**2)*(other**2)
                for D in (3*F(x), fourth)]

    W = penalties(p, P, R)
    V = penalties(q, R, P)
    offset = (F(p)+F(q)-F(s)+s**4)*10000-11*fourth
    for length in (s, one-2*s):
        gross = 9*denominator*fourth*(offset+10000*length**4)
        for A, B in product(W, V):
            gap = gross-A-B
            assert len(gap) == 91 and all(i+j <= 12 for i, j in gap)
            if min(gap.values()) > 0:
                break
        else:
            return False
    return True


def midpoint(x, y):
    return tuple((a+b)/2 for a, b in zip(x, y))


def recurse(t, k, bins):
    if verify(t):
        bins[k] += 1
        return
    assert k < 10
    x, y, z = t
    a, b, c = midpoint(y, z), midpoint(x, z), midpoint(x, y)
    for child in ((x, b, c), (a, y, c), (a, b, z), (a, b, c)):
        recurse(child, k+1, bins)


if __name__ == "__main__":
    a, s = Q(1, 22), Q(3, 8)
    bins = Counter()
    recurse(((a, a), (s-a, a), (s/2, s/2)), 0, bins)
    assert sum(Q(n, 4**k) for k, n in bins.items()) == 1
    assert sum(bins.values()) == 25 and max(bins) == 8
    print("Gap exceeds 11/10000, triangular leaves by depth", sorted(bins.items()))

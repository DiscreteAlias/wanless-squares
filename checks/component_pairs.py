"""Closed rational enclosures for the two-component comparison."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

L, H, A = Q(1, 22), Q(29, 88), Q(3, 8)
cap = Q(1, 3)


def F(p):
    return 1-p-(1-p)**4


def g(z):
    return 2*z+4*z*z


def W(p):
    return p*(1-p)*g(min(cap, F(p))/(2-p))


def constants():
    assert H == A-L < cap
    floor = 3*L-9*L*L
    assert floor == Q(57, 484) < Q(".21")
    assert Q(".45")-floor < cap
    early, final = cap/(3-cap), cap/(2-cap)
    assert early == Q(1, 8) and final == Q(1, 5)
    assert g(early) == Q(5, 16) < (1-cap)**2
    assert g(final)+final < 1
    a = Q(13, 50)
    assert g(cap/(2-a)) < (1-a)**2
    assert a*(1-a)*(2-a) == Q(41847, 125000) > cap
    assert 2-6*cap+3*cap**2 > 0
    assert 4*(1-H)**3 > 1
    # The small offset t of a mixed pair with t < p.
    v, t = 1-A, Q(".17")
    assert 4*(v+t)**3 > 2 > 3*A**2
    assert (v+t)**4-t**3 > v*v


def compare():
    target = Q(".0011")
    boxes = [(L, H, L, H, 0)]
    accepted = skipped = depth = 0
    low = 1
    while boxes:
        a, b, c, d, k = boxes.pop()
        depth = max(depth, k)
        assert k <= 30 and L <= a < b <= H and L <= c < d <= H
        s, t = a+c, min(A, b+d)
        if c > b or s > A:
            skipped += 1
            continue
        lower = F(a)+F(c)-F(s)+s**4+min(s, 1-2*t)**4-W(b)-W(d)
        if lower > target:
            low = min(low, lower)
            accepted += 1
        elif b-a >= d-c:
            m = (a+b)/2
            boxes.extend([(a, m, c, d, k+1), (m, b, c, d, k+1)])
        else:
            m = (c+d)/2
            boxes.extend([(a, b, c, m, k+1), (a, b, m, d, k+1)])
    assert low > target
    print("Accepted", accepted, "skipped", skipped, "depth", depth)
    print("Certified gap exceeds", target)
    assert (accepted, skipped, depth) == (293, 7, 25)


if __name__ == "__main__":
    constants()
    compare()

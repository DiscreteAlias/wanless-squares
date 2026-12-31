"""Check the constants and the stronger fixed-side trace gain."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"checks"))
from cut_descent import regular, trace

if not __debug__:
    raise RuntimeError("Assertions required")


def bounds():
    assert 1/Q(22, 43)-1 == Q(21, 22)
    assert 1/Q(5, 8)-1 == Q(3, 5)
    assert 4*Q(1, 12)*Q(3, 4) == Q(1, 4)
    b, u = Q(1, 6), Q(".05")
    assert max(Q(".14")/3, Q(".10")*Q(2, 5)) < u
    r = Q(3, 5)-b
    assert r == Q(13, 30) and 1-u/r > Q(".88")
    assert r-u > (1+b)*(1+b-Q(".88"))
    assert (3*b+b*b)/2 == Q(19, 72) < Q(".27")
    for y, c, goal in [(Q(2, 3), Q(".14"), Q(1469, 45000)),
                       (Q(3, 5), Q(".10"), Q(209, 1000))]:
        assert 1+2*y-c*(Q(25, 6)-2*y) > 0
        gap = y+y*y-c*(Q("5.37")+Q(25, 6)*y-y*y)
        assert gap == goal > 0
        print("Short-increment surplus factor at", y, gap)


def test_fixed():
    # Both matrices have positive degree. The strict bound has no half-side
    # restriction once the smaller optimizer has a complete component.
    pairs = 0
    for n in range(2, 6):
        levels = regular(n)
        for j in range(1, n):
            for k in range(1, n-j+1):
                required = (j+k)**4-j**4-4*j**3*k
                for a, b in product(levels[j], levels[k]):
                    if any(x & y for x, y in zip(a, b)):
                        continue
                    assert trace(tuple(x+y for x, y in zip(a, b)))-trace(a) > required
                    pairs += 1
    assert pairs == 98732
    print("Strict disjoint-pair checks", pairs)


if __name__ == "__main__":
    bounds()
    test_fixed()

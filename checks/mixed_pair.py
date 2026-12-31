"""Trimming at a nonedge. Direct graph changes and rational bounds."""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from remainder_budgets import samples, score, shrink

if not __debug__:
    raise RuntimeError("Assertions required")


def lines(shore, d):
    return [sum(t*(d-t) for y in shore for t in [len(x & y)]) for x in shore]


def edits():
    tested = indirect = 0
    for A, n, d in samples():
        trace, R, C = score(A, n, d)
        r, c = lines(R, d), lines(C, d)
        H, delta = n*d**3-trace, max(r+c)
        assert sum(r) == sum(c) == H
        saving_r, saving_c = [0]*n, [0]*n
        total = 0
        for i in range(n):
            for j in set(range(n))-R[i]:
                other, P, used = shrink(A, n, d, i, j, R, C)
                loss = trace-other
                saving = d*(2*d-1)**2-loss
                assert saving >= 2*(r[i]+c[j])-4*d*P
                total += saving
                saving_r[i] += saving
                saving_c[j] += saving
                indirect += used
                tested += 1
        assert sum(saving_r) == sum(saving_c) == total >= 4*(n-2*d)*H
        for h, saving in zip(r+c, saving_r+saving_c):
            # Average only over nonneighbors of the chosen line.
            assert saving >= 2*((n-d)*h+H-d*delta)-4*d*h
    assert (tested, indirect) == (7462, 1)
    print("Nonedge trims", tested, "indirect", indirect)


def f(x):
    return 1-x-(1-x)**4-x**4


def scalars():
    u, z, cap = Q(3, 8), Q(".16"), Q(".41")
    assert Q(25, 18)*Q(9, 20)+u == 1
    assert (4-Q(21, 8))**2 < 2
    assert Q("1.5")-Q(".30")/3 == Q("1.4") > Q("1.2")
    assert 3-9*Q(".10") == Q("2.1")
    assert Q("1.2")/6 == Q(1, 5)
    assert Q(1, 21) < Q(1, 3)
    assert Q(1, 22) < Q(".10") < u
    h = Q(1, 50)
    assert 3*(Q(".1")+h) < cap
    assert f(Q(1, 3)) == Q(37, 81)
    assert -1+4*Q(2, 3)**3-4*Q(1, 3)**3 == Q(1, 27)
    assert f(Q(1, 3))+(u-Q(1, 3))/27 == Q(11, 24)
    assert Q(11, 24)-3*h*(1-h)**2 < cap
    assert cap/(3-u) < z < Q(1, 4)
    rate = 2+4*z
    assert rate == Q("2.64") and rate*z < 2*(1-z) and 1-rate*z > z
    assert 2-u > (1+rate)*cap
    kink = Q(121, 400)
    v = Q(".36")
    slope = 4*(1-v)**3-4*v**3-1
    assert slope < 0 < slope+Q(".15")
    assert f(v)+slope*(u+h-v)-3*h*(1-h)**2+Q(".15")*(u-kink) < cap
    t = Q(".045")
    s = u-t
    assert h < t and s < Q(1, 3)
    assert 4*(1-s)**3-8*s**3-3*Q(".17")**2 > 0
    assert -6*(t+h)+4*s**3+Q(".15") < 0
    gap = f(u+h)-3*h*(1-h)**2+t-t**3-f(s)+s**4
    gap += Q(".15")*(u-kink)
    assert gap == Q(57123, 800000000) > 0
    print("Companion gap", gap)


if __name__ == "__main__":
    scalars()
    edits()

"""Finite tests of the two different one-step changes of order."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def score(A, n, r):
    assert len(A) == n*r
    rows = [set() for _ in range(n)]
    cols = [set() for _ in range(n)]
    for i, j in A:
        rows[i].add(j)
        cols[j].add(i)
    assert all(len(X) == r for X in rows + cols)
    S = sum(comb(len(x & y), 2) for x, y in combinations(rows, 2))
    return 4*S + n*r*(2*r-1), rows, cols


def matching(I, J, A):
    right = {}

    def extend(i, seen):
        for j in sorted(J-seen):
            if (i, j) not in A:
                continue
            seen.add(j)
            if j not in right or extend(right[j], seen):
                right[j] = i
                return True
        return False

    for i in sorted(I):
        extend(i, set())
    return {(i, j) for j, i in right.items()}


def reduce_degree(A, n, t, i, j):
    # Delete the endpoints of an edge, then lower remaining degrees to t-1.
    d = n-t
    I = {k for k in range(n) if (k, j) not in A}
    J = {k for k in range(n) if (i, k) not in A}
    B = {(a, b) for a, b in A if a != i and b != j}
    F = matching(I, J, B)
    assert len(F)*t >= len(B & set(product(I, J)))
    B -= F
    for a, b in F:
        I.remove(a)
        J.remove(b)
    miss = len(I)
    for a, b in zip(sorted(I), sorted(J), strict=True):
        assert (a, b) not in B
        k, l = next((k, l) for k, l in product(range(n), repeat=2)
                    if (k, b) in B and (a, l) in B and (k, l) not in B)
        B -= {(a, l), (k, b)}
        B.add((k, l))
    assert miss == d-len(F)
    C = {(a-(a>i), b-(b>j)) for a, b in B}
    return score(C, n-1, t-1)[0], miss


def samples():
    rng = Random(329)
    counts = 0
    for n in range(2, 14):
        for t in range(1, n):
            A = {(i, (i+s) % n) for i in range(n) for s in range(t)}
            for steps in (0, 5*n):
                for _ in range(steps):
                    (i, j), (k, l) = rng.sample(sorted(A), 2)
                    if (i, l) not in A and (k, j) not in A:
                        A -= {(i, j), (k, l)}
                        A.update(((i, l), (k, j)))
                yield A, n, t
                counts += 1
    assert counts == 156


def degree_tests():
    tested = indirect = 0
    for A, n, t in samples():
        d = n - t
        trace, R, C = score(A, n, t)
        holes = loss = 0
        for i, j in A:
            p = sum((a, b) not in A for a, b in product(C[j], R[i]))
            other, missed = reduce_degree(A, n, t, i, j)
            assert t*missed <= p
            loss += trace - other - t**4 + (t-1)**4
            holes += p
            indirect += int(missed > 0)
            tested += 1
        assert holes == n*t**3 - trace
        assert loss*t <= len(A)*t*d*(2*t-1)**2 - 4*holes*(t-1)
    print("Removed edges and cases using an indirect step", tested, indirect)
    assert tested and indirect


def scalars():
    assert Q(8, 27) + Q(35, 216) > Q(9, 20)
    for d in range(2, 200):
        for t in range(1, d):
            a = Q(t, d)
            if a >= Q(1, 2):
                assert 1 - a**4 - a*a*(1-a)**2 > 4*(1-a)*a*a
            if a > Q(2, 3):
                v = a-Q(1, 3)
                assert Q(2, 9) + v*(1-v) > a-a**4-2*(1-a)**4
    print("Remainder comparisons passed")


def shrink(A, n, d, i, j, R, C):
    # Keep the degree d while removing two nonadjacent vertices.
    B = {(x, y) for x, y in A if x != i and y != j}
    I, J = set(C[j]), set(R[i])
    P = sum((x, y) in B for x, y in product(I, J))
    F = matching(I, J, set(product(I, J))-B)
    assert d*(d-len(F)) <= P
    B |= F
    for x, y in F:
        I.remove(x)
        J.remove(y)
    for x, y in zip(sorted(I), sorted(J), strict=True):
        k, l = next((k, l) for k, l in sorted(B)
                    if (k, y) not in B and (x, l) not in B)
        B.remove((k, l))
        B.update(((k, y), (x, l)))
    after = {(a-(a>i), b-(b>j)) for a, b in B}
    return score(after, n-1, d)[0], P, bool(I)


def fixed_tests():
    tested = indirect = 0
    for A, n, d in samples():
        trace, R, C = score(A, n, d)
        for i in range(n):
            loss = total = 0
            h = sum(len(R[i] & r) * (d-len(R[i] & r)) for r in R)
            for j in set(range(n)) - R[i]:
                new, P, used = shrink(A, n, d, i, j, R, C)
                loss += trace - new
                total += P
                indirect += int(used)
                tested += 1
            assert total == h
            assert loss <= (n-d)*(d*(2*d-1)**2-2*h)+4*d*h
    print("Removed nonedges and cases using an indirect step", tested, indirect)
    assert tested and indirect


def near_constants():
    # Check the polynomial identity after clearing 2-u and cancelling u.
    # Both sides have degree at most four.
    for u in map(Q, range(5)):
        z0 = 3-9*u
        lhs = 3*(2-u)**2-(1-u)*(2*(2-u)*z0+4*u*z0**2)
        assert lhs == 3*u*(3*u-2)*(36*u**2-34*u-1)
    assert Q(21, 100) / Q(19, 10) < Q(1, 8)
    for u in (Q(1, 10), Q(3, 10)):
        v = 1-u
        assert min((2-u)/8, v-v**4-Q(5, 16)*v*u) > Q(21, 100)
    for A, r in ((Q(1, 5), Q(43, 100)), (Q(143, 1000), Q(3, 8)),
                 (Q(13, 250), Q(31, 100))):
        assert 9*(1+r*r)/(1+r)**2 < 6-4*A+A*A

    # Row concentration and trimming.
    assert 2*Q(3, 40) < Q(4, 25)
    assert Q(5, 4)*Q(3, 40)/Q(9, 10) < Q(11, 100)
    assert Q(25, 18)*Q(9, 20)+Q(7, 20) < 1
    assert 2*Q(15, 16)*Q(7, 8) == Q(105, 64)
    assert Q(105, 64)/16 > Q(3, 40)
    assert Q(576, 105) < Q(28, 5)
    assert Q(768, 105)*Q(3, 40) < Q(11, 20) < Q(561, 1000)

    # A triple near zero, then the mixed case of four components.
    r = Q(3, 8)
    assert (r+r*r)/10 < Q(13, 250)
    assert (1+r*(1+Q(31, 100)))/10 < Q(3, 20)
    assert Q(3, 2)*(1-2/Q(385, 100)) > Q(72, 100)
    x, y = Q(8, 31), Q(2, 25)
    assert (1+x*x+y*y)/(1+x+y)**2 == Q(644469, 1075369) < Q(3, 5)
    assert (6-4*Q(3, 20)+Q(3, 20)**2)/9 > Q(3, 5)
    assert (Q(9, 20)-2*Q(21, 100))/Q(21, 10) == Q(1, 70)
    assert Q(1, 3)+Q(1, 70) < Q(7, 20)
    assert Q(3, 20)/9 * (1-2/Q(365, 100)) == Q(11, 1460) > r/(1+r)/70
    print("Shortfall and concentration constants passed")


if __name__ == "__main__":
    scalars()
    degree_tests()
    fixed_tests()
    near_constants()

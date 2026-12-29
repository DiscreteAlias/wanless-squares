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


if __name__ == "__main__":
    scalars()
    degree_tests()

"""Reproduce the exact two-deletion comparisons. Run from the project root."""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def check(test, data):
    if not test:
        raise ArithmeticError(data)


def endpoints():
    for d, margin in zip((7, 8, 9), (F(226, 2401), F(21, 512), F(43, 6561)), strict=True):
        u, c = F(2, d), F(d+1, 2*d)
        for y in (u, F(d-1, 2*d)):
            check(4*y*(d-1-(d+1)*y) > d*c, (d, y))
        check(c*(7-u)/d-(1-u)+(1-u)**4 == margin, (d, margin))
    rho = F(53, 16)
    check(3+F(25, 80) == rho, rho)
    for u in (F(0), F(1, 5)):
        L = 1-2*u
        check(2-F(13, 2)*u+2*u*u > 0, u)
        check(4-3*u-u**2 > rho, u)
        check(4-9*u-3*u*u > rho*(1-2*u), u)
        check(4-10*u-12*u*u > rho*(1-3*u), u)
        check(4*L*(1+u) > rho*(1-u) and 6*L > rho, u)
    check(F(3, 5)*(2-F(634, 1000)) > F(634, 1000), "large endpoint")
    print("Two-deletion rational comparisons passed")


def score(edges, d):
    n = 2*d+1
    rows, cols = [0]*n, [0]*n
    for i, j in edges:
        rows[i] |= 1 << j
        cols[j] |= 1 << i
    check(all(x.bit_count() == d for x in rows+cols), d)
    return sum(comb((a & b).bit_count(), 2) for a, b in combinations(rows, 2))


def repair(d, indirect):
    # The exterior before modification is a complete (d+1)-block minus a matching.
    S = range(d, 2*d+1)
    edges = {(i, j) for i in range(d) for j in range(d)}
    edges.update((i, j) for i in S for j in S if i != j)
    w, z, k = d, d+1, d+2
    edges.remove((0, 0))
    edges.update(((0, z), (w, 0)))
    if indirect:
        edges.remove((w, k))
        edges.remove((k, z))
        edges.add((k, k))
    else:
        edges.remove((w, z))
    before = score(edges, d)
    edges.remove((0, z))
    edges.remove((w, 0))
    edges.add((0, 0))
    if (w, z) not in edges:
        edges.add((w, z))
        check(score(edges, d) > before, d)
        return 1
    count = 0
    for x in S:
        for y in S:
            if (x, z) in edges or (w, y) in edges or (x, y) not in edges:
                continue
            new = (edges-{(x, y)}) | {(x, z), (w, y)}
            check(score(new, d) > before, (d, x, y))
            count += 1
    check(count > 0, d)
    return count


if __name__ == "__main__":
    endpoints()
    for indirect in (False, True):
        count = sum(repair(d, indirect) for d in range(3, 41))
        print("Indirect" if indirect else "Direct", "one-hole repairs:", count)

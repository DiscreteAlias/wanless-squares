"""Exact checks of the 5/7 connected construction, assuming the Hamming bound.

Run with python3 check.py.  Small orders below the proposed threshold exercise
the counting argument only. Nothing here infers a universal stability bound.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb


def require(ok, where):
    if not ok:
        raise ValueError(where)


def residual(i, j):
    # 12 by 12 quotient with identical rows and columns inside each blow-up.
    if min(i, j) < 5:
        return max(i, j) >= 5
    if min(i, j) < 9:
        return (i-5)//2 == (j-5)//2
    return i != j


def optimum(q, m):
    n = (7*q+5)*m
    h = 7*(q-1)*m

    def edge(i, j):
        if min(i, j) < h:
            return i//(7*m) == j//(7*m)
        return residual((i-h)//m, (j-h)//m)

    return [sum(1 << j for j in range(n) if edge(i, j)) for i in range(n)]


def transpose(A):
    return [sum(1 << i for i, row in enumerate(A) if row >> j & 1)
            for j in range(len(A))]


def squares(A):
    return sum(comb((a & b).bit_count(), 2) for a, b in combinations(A, 2))


def checked(A, d):
    cols = transpose(A)
    require(all(row.bit_count() == d for row in A+cols), "degree")
    rows = {0}
    while True:
        touched = 0
        for i in rows:
            touched |= A[i]
        new = {i for i, row in enumerate(A) if touched & row}
        if new == rows:
            break
        rows = new
    require(len(rows) == len(A), "connectivity")
    return squares(A)


def cost(m, q):
    return (q-1)*(7*m-1)**2 + 23*m*m-14*m+1


def kernels():
    for m in (1, 2, 4):
        D = optimum(1, m)
        paths = {True: Counter(), False: Counter()}
        for i, row in enumerate(D):
            for j, col in enumerate(transpose(D)):
                k = sum((row & D[r]).bit_count()
                        for r in range(len(D)) if col >> r & 1)
                edge = bool(row >> j & 1)
                paths[edge][k] += 1
                require((edge and k == 23*m*m) ==
                        (min(i, j) >= 9*m and i//m != j//m), "cheapest edge")
        for bit, model in [(True, {23: 6, 24: 8, 39: 70}),
                           (False, {14: 25, 20: 32, 22: 3})]:
            require(paths[bit] == {k*m*m: v*m*m for k, v in model.items()},
                    ("kernel distribution", m, bit, paths[bit]))
    print("PASS all residual kernels and cheapest edge locations at m = 1, 2, 4")


def cycles():
    count = 0
    for q in (2, 3, 5):
        for m in (1, 2, 3):
            A = optimum(q, m)
            baseline = squares(A)
            n, d, h = len(A), 7*m, 7*(q-1)*m
            require(4*baseline+n*d*(2*d-1) == (2401*q+659)*m**4,
                    "unrestricted construction trace")
            for i in range(h, n, m):
                for j in range(h, n, m):
                    if not (A[i] >> j & 1):
                        continue
                    holes = [(k*d, k*d) for k in range(q-1)] + [(i, j)]
                    B = A.copy()
                    for (r, c), (_, c2) in zip(holes, holes[1:]+holes[:1]):
                        B[r] ^= (1 << c) | (1 << c2)
                    loss = baseline - checked(B, d)
                    require((loss == cost(m, q)) ==
                            (i >= h+9*m and j >= h+9*m and i != j),
                            ("cycle equality", m, q, i, j))
                    require(loss >= cost(m, q), "cycle loss")
                    count += 1
    print("PASS", count, "connected cycles including all 84 residual edge types")


def extra():
    # For q = 2, j = 1 a full block cannot admit an internal addition.
    # It has one crossing in and one out. The residual has two deletions
    # and one internal insertion at a zero of D. Enumerate each possibility
    # after fixing the complete-block endpoints by symmetry.
    for m in (1, 2):
        D = optimum(1, m)
        baseline = squares(D)
        cols = transpose(D)
        losses = Counter()
        for r, row in enumerate(D):
            for c, col in enumerate(cols):
                if row >> c & 1:
                    continue
                for a in range(len(D)):
                    if not (col >> a & 1):
                        continue
                    for b in range(len(D)):
                        if not (row >> b & 1):
                            continue
                        B = D.copy()
                        B[r] ^= (1 << b) | (1 << c)
                        B[a] ^= 1 << c
                        losses[baseline-squares(B)-(23*m*m-14*m+1)] += 1
        require(sum(losses.values()) == 60*49*m**4, "extra enumeration")
        require(min(losses) == m*m-2*m, ("extra minimum", m, losses))

        # Test a full connected example realizing the measured minimum.
        A = optimum(2, m)
        r, b, a = 16*m, 17*m, 18*m
        B = A.copy()
        B[0] ^= 1 | (1 << b)
        B[r] ^= (1 << b) | (1 << r)
        B[a] ^= (1 << r) | 1
        require(squares(A)-checked(B, 7*m) == cost(m, 2)+m*m-2*m,
                "two-deletion example")
        print("PASS m =", m, "q = 2, j = 1,", sum(losses.values()),
              "residual edits, minimum excess =", min(losses))


def scalar():
    # q >= 2, m >= 10000*q, 1 <= j, j+1 <= 98*q.
    complete = (7-F(1, 20000))**2
    residual_floor = 1-F(14, 20000)
    pair_cap = F(3*7*98, 2*10000) + F(98**2, 2*10000**2)
    require(complete > 1 and residual_floor > F(999, 1000), "linearity")
    require(pair_cap < F(103, 1000), "pairs")
    require(residual_floor-pair_cap > F(896, 1000), "strict excess")
    print("PASS m >= 10000 q gives pair correction below 0.103 j m^2",
          "and net excess above 0.896 j m^2")


if __name__ == "__main__":
    kernels()
    cycles()
    extra()
    scalar()

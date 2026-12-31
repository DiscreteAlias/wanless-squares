"""A Hall obstruction and constructive checks of growth on the original grid."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

import numpy as np
from scipy.optimize import linear_sum_assignment

if not __debug__:
    raise RuntimeError("Assertions required")


def trace(M):
    gram = M @ M.T
    return int((gram * gram).sum())


def hall():
    # First unit of side 26. Outside row sizes 26,19 and column sizes 20,25.
    M = np.zeros((71, 71), dtype=np.int64)
    M[:26, :26] = 1
    A = M[26:, 26:]
    A[:26, :20] = 1
    A[26:, 20:] = 1
    for i, k in product(range(26), range(6)):
        A[i, 20+(i+k) % 25] = 1
    for i in range(19):
        M[i, i] = 0
        M[52+i, i] = M[i, 52+i] = 1
    assert all((M.sum(axis) == 26).all() for axis in (0, 1))
    mixed = max((26-i)*(26-j)+i*j+min(i, 26-j)+min(j, 26-i)
                for i, j in product(range(27), repeat=2) if 0 < i+j < 52)
    outside = max(i*j+(26-i)*(26-j)+min(6*i, 7*(26-j))
                  for i in range(7, 27) for j in range(1, 21))
    assert outside == 562 < mixed == 651 < M[:26, :26].sum() == 657
    # The first 26 outside rows together have zeros in only 25 columns.
    assert np.count_nonzero((A[:26] == 0).any(axis=0)) == 25
    # A packing of size 44 and a direct repair for the last pair.
    pairs = [(i, 20+(i+6) % 25) for i in range(25)]+[(26+i, i) for i in range(19)]
    B = A.copy()
    for i, j in pairs:
        assert not B[i, j]
        B[i, j] = 1
    assert B[25, 19] and B[26, 26] and not (B[26, 19] or B[25, 26])
    B[26, 26] = 0
    B[26, 19] = B[25, 26] = 1
    assert all((B.sum(axis) == A.sum(axis)+1).all() for axis in (0, 1))
    return M


def euclid(n, d):
    M = np.ones((n, n), dtype=np.int64)
    if n == d:
        return M
    if n < 2*d:
        return M-euclid(n, n-d)
    M[:d, d:] = M[d:, :d] = 0
    M[d:, d:] = euclid(n-d, d)
    return M


def perturb(n, d, holes, circulant, concentrate, rng):
    M = np.zeros((n+d, n+d), dtype=np.int64)
    M[:d, :d] = 1
    A = M[d:, d:]
    if circulant:
        offsets = rng.choice(n, size=d, replace=False)
        for i in range(n):
            A[i, (offsets+i) % n] = 1
    else:
        A[:] = euclid(n, d)
    for _ in range(holes):
        for trial in range(10000):
            i, j = rng.integers(d, size=2)
            r, s = rng.integers(n, size=2)+d
            if concentrate and trial < 20:
                r = d
            if M[i, j] and M[r, s] and not M[r, j] and not M[i, s]:
                M[i, j] = M[r, s] = 0
                M[r, j] = M[i, s] = 1
                break
        else:
            raise ArithmeticError("No switch found")
    return M


def repair(B, i, j):
    if not B[i, j]:
        B[i, j] = 1
        return 0
    R, C = np.flatnonzero(B[:, j] == 0), np.flatnonzero(B[i, :] == 0)
    edges = np.argwhere(B[np.ix_(R, C)])
    if len(edges):
        r, c = R[edges[0, 0]], C[edges[0, 1]]
        B[r, c] = 0
        B[i, c] = B[r, j] = 1
        return 1
    S = np.flatnonzero(B[:, C].sum(1))
    V = np.flatnonzero(B[R, :].sum(0))
    s, z = np.argwhere(B[np.ix_(S, V)] == 0)[0]
    s, z = S[s], V[z]
    r = R[np.flatnonzero(B[R, z])[0]]
    c = C[np.flatnonzero(B[s, C])[0]]
    B[s, c] = B[r, z] = 0
    B[i, c] = B[s, z] = B[r, j] = 1
    return 2


def check(M, n, d, h):
    # n is the original degree parameter, d is the smaller degree.
    # No optimality of M or maximality of its chosen square is needed here.
    assert Q(22, 43) <= Q(d, n) <= Q(3, 5) and d >= 25
    assert 50*h < 7*d*(2*d-n) and d*d-M[:d, :d].sum() == h
    assert all((M.sum(k) == d).all() for k in (0, 1))
    U = np.pad(M, ((0, 1), (0, 1)))
    U[-1, -1] = 1
    U[:d, -1] = U[-1, :d] = 1
    original, enlarged = trace(M), trace(U)
    assert enlarged-original >= (d+1)**4-d**4-4*((d+1)**2-d*d)*h
    A = M[d:, d:]
    K = A @ A.T @ A
    weights = (1-A)*(K+2*(d+1)**2)
    # SciPy proposes a packing. Check its required price with integer arithmetic.
    rows, cols = linear_sum_assignment(-weights)
    assert set(rows) == set(cols) == set(range(n))
    packed = sum(int(weights[i, j]) for i, j in zip(rows, cols))
    assert (n-d)*packed >= int(weights.sum())-2*h*(d*d+2*(d+1)**2)
    W = U.copy()
    B = W[d:-1, d:-1]
    left = []
    for i, j in zip(rows, cols):
        if A[i, j]:
            left.append((i, j))
        else:
            B[i, j] = 1
    edits = [repair(B, i, j) for i, j in left]
    assert all((W.sum(k) == d+1).all() for k in (0, 1))
    tangent = int(((U @ U.T @ U)*(W-U)).sum())
    assert tangent >= packed-2*(d+1)**2*n
    final = trace(W)
    assert final-enlarged >= 4*tangent
    delta = final-(d+1)**4-original+d**4
    assert delta*750 > n**3
    return edits


def main():
    assert check(hall(), 45, 26, 19) == [1]
    print("Hall obstruction and one-deletion completion passed", flush=True)
    rng = np.random.default_rng(7260)
    stats = Counter()
    for d in range(25, 51):
        for n in range((5*d+2)//3, 43*d//22+1):
            cap = (7*d*(2*d-n)-1)//50
            for circulant in (False, True):
                for concentrated, h in [(False, 0), (True, 1), (False, cap), (True, cap)]:
                    M = perturb(n, d, h, circulant, concentrated, rng)
                    edits = check(M, n, d, h)
                    stats["trials"] += 1
                    stats["nonzero"] += int(h > 0)
                    stats["complete packing"] += int(not edits)
    assert stats["trials"] == 2272 and stats["nonzero"] == 1704
    print(dict(stats))


if __name__ == "__main__":
    main()

"""Direct tests for the two-block edit and the all-remainder bound."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def check_constants():
    def bound(u):
        return (9 / (10 * (1 + u)) + (1 + u) / (16 * (1 - u)**2)
                + u / 2 + u**2 * (1 - u)**2 / (1 + u))

    end = Q(1, 7)
    assert bound(Q(0)) == Q(77, 80)
    assert bound(end) == Q(239371, 246960) < Q(97, 100)
    assert 6 * end - 6 + 8 / (1 + end)**3 > 0
    assert 6 - 24 / (1 + end)**4 < 0
    for d, expected in enumerate((3, 6, 12, 21, 34), start=2):
        assert (9 * d**5 - 1) // (80 * (d - 1)**2) == expected
        assert 100 * expected < 97 * d**2
    for d in range(7, 501):
        A = d * (d + 1) // 2
        B = 2 * (d - 1)**2
        vertex = Q(A * d + B, 2 * B)
        peak = (A * d + B) * vertex - B * vertex**2
        assert (Q(9, 20) * d**4 + peak) / (A * d**2) == bound(Q(1, d))
        for e in range((d - 1) // 2 + 1):
            assert 4 * (d**2 - d - (d + 1) * e) >= B


def census(edges, d):
    n = 3 * d
    rows, cols = [0] * n, [0] * n
    for i, j in edges:
        rows[i] |= 1 << j
        cols[j] |= 1 << i
    assert len(edges) == n * d
    assert all(x.bit_count() == d for x in rows + cols)
    squares = sum(comb((x & y).bit_count(), 2) for x, y in combinations(rows, 2))
    unit = (1 << (2 * d)) - 1
    internal = sum(comb((x & y & unit).bit_count(), 2)
                   for x, y in combinations(rows[:2*d], 2))
    # Count the holes in every edge neighborhood directly.
    charges = [0] * n
    for i, j in edges:
        charges[i] += sum((rows[i] & ~rows[k]).bit_count()
                          for k in range(n) if (cols[j] >> k) & 1)
    assert sum(charges) == n * d**3 - n * d * (2 * d - 1) - 4 * squares
    return squares, internal, charges


def exercise(d, H, J, cross, rng, mode):
    # A third full block supplies an exterior. Randomly join the loose edges
    # through distinct holes there. The concentrated cases allow shared endpoints.
    blocks = [range(j*d, (j+1)*d) for j in range(3)]
    base = set().union(*(set(product(S, S)) for S in blocks))
    old = base - H - J
    holes = H | J
    outward = [i for i, _ in sorted(holes)]
    inward = [j for _, j in sorted(holes)]
    pooled = holes.copy()
    if cross:
        i, v = rng.choice(sorted(H))
        w, j = rng.choice(sorted(J))
        old.add((i, j))
        outward.remove(i)
        inward.remove(j)
        pooled = holes - {(i, v), (w, j)} | {(w, v)}
    rng.shuffle(outward)
    rng.shuffle(inward)
    ext = blocks[-1]
    available = list(product(ext, ext))
    rng.shuffle(available)
    if mode:
        available.sort(key=lambda pair: pair[mode-1])
    for i, j in zip(outward, inward, strict=True):
        a, z = next((a, z) for a, z in available if (a, z) in old
                    and (i, z) not in old and (a, j) not in old)
        old.remove((a, z))
        old.update(((i, z), (a, j)))

    def lines(active):
        other = set(range(2*d)) - active
        taken = active | set(sorted(other)[:d-len(active)])
        return taken, other - taken

    R, S = lines({i for i, _ in holes})
    C, T = lines({j for _, j in holes})
    boundary = {(i, j) for i, j in old if max(i, j) >= 2*d}
    new = boundary | (set(product(R, C)) - pooled) | set(product(S, T))
    a, inside, charges = census(old, d)
    b, after, _ = census(new, d)
    p, q = len(H), len(J)
    for part, e in enumerate((p, q)):
        assert sum(charges[part*d:(part+1)*d]) >= 4*e*(d**2-d-(d+1)*e)
    assert b > a
    if cross:
        assert after - inside >= (d-1)*(d+1-p-q) + (p-1)*(q-1)
        assert b - after >= a - inside - p - q
    else:
        assert after - inside == p*q
        assert b - after >= a - inside
    return b - after < a - inside


def parity():
    # Two groups of d-1 identical rows, two split rows and one full component.
    for d in range(8, 41, 2):
        h = d // 2
        edges = set(product(range(2*d, 3*d), repeat=2))
        for j in (0, d):
            edges.update(product(range(j, j+d-1), range(j, j+d)))
            edges.update(product([d-1], range(j, j+h)))
            edges.update(product([2*d-1], range(j+h, j+d)))
        charges = census(edges, d)[2]
        assert charges[:d-1] == charges[d:2*d-1] == [d*h]*(d-1)
        assert charges[d-1] == charges[2*d-1] == 2*(d-1)*h*h
        assert sum(charges[:2*d]) >= d*d*(d+1)
        assert (d-1)*h*h >= d*(d+1)//2 + d*(d-1)//2
        assert 2*h*h - ((h-1)**2+1+h*h) == d-2 >= h
    print("Even-degree split classes passed")


def test():
    check_constants()
    parity()
    rng = Random(1959)
    cases = [0, 0]
    losses = 0
    for d in range(3, 15):
        for p in range(1, d-1):
            for q in range(1, d-p):
                for mode in range(3):
                    for cross in (0, 1):
                        def pattern(t, count):
                            s = range(t*d, t*d+d)
                            if mode == 0:
                                return set(rng.sample(list(product(s, s)), count))
                            verts = rng.sample(s, count)
                            if mode == 1:
                                return {(s.start, j) for j in verts}
                            return {(i, s.start) for i in verts}
                        losses += exercise(d, pattern(0, p), pattern(1, q),
                                           cross, rng, mode)
                        cases[cross] += 1
    assert cases == [1092, 1092] and losses > 0
    print("Uniform bound constants passed")
    print("Block edits, zero and one crossing", *cases)
    print("Strict gains despite fewer mixed squares", losses)


if __name__ == "__main__":
    test()

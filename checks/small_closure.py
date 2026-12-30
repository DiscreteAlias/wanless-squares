"""Independent small-degree comparison for shortfall-five/six equality.

Run python3 small_closure.py. Standard library only. Checks every positive
remainder through degree 10 and the degree-11 inner side 28. Assumes the
one-hole exclusion, signed quarter removal, and corrected crossing count.
"""
from functools import cache
from itertools import combinations_with_replacement


def trace(n, d):
    return (n // d) * d**4 + trace(d, n % d) if d else 0


def ceil(a, b):
    return -(-a // b)


@cache
def ferrers(m):
    """Maximum trace of an m-square with each possible number of ones."""
    values = [0] * (m**2 + 1)
    for rows in combinations_with_replacement(range(m + 1), m):
        count = sum(rows)
        value = sum((2 * k + 1) * r**2 for k, r in enumerate(reversed(rows)))
        values[count] = max(values[count], value)
    return values


def removal(d, t, h):
    assert 4 * t <= d**2
    if h < 0:
        return 2 * (d**2 - t) * h
    return (2 * d**2 + 4 * t) * t * h // d**2


@cache
def corners(d, t, width, A, B, G, H, price):
    """Maxima in order 00, 10, 01, 11. G=0 or H=0 means no active edge."""
    def line(a, b, cap):
        if not cap:
            return 0
        p = min(a, width)
        return max(
            2 * (d - a) * g + p * (g + 2 * min(width, d - g))
            - 2 * a * max(0, g - b) - price * g
            for g in range(1, 1 + min(cap, d - b, t + 1 - a))
        )

    values = []
    for a in range(1, A + 1):
        for b in range(1, 1 + min(t + 1 - a, B)):
            base = 2 * d * (a + b) - 4 * a * b + min(a * b, t)
            u, v = line(a, b, G), line(b, a, H)
            values.append((base, base + u, base + v, base + u + v - 4 * a * b))
    return tuple(map(max, zip(*values)))


def first(d, t, support):
    a = min(d - 1, t, support)
    g = d - ceil(t, d)
    both = corners(d, t, d, a, a, g, g, 0)[3]
    return min(removal(d, t, t), t * (-4 * d**2 + 6 * t + both))


def moment(count, cap):
    if not count:
        return 0
    q, r = divmod(count, cap)
    return q * cap**2 + r**2


def disproved(d, m, e, x, y, f, required):
    """Test one forward-count split. True if every terminal bound is strict."""
    low = ceil(e, d)
    top_a = min(d - ceil(y, m), m + e - x, e)
    top_b = min(d - ceil(x, m), m + e - y, e)
    if min(top_a, top_b) < low:
        return True

    def bound(A, B, row_min, col_min, price):
        G = min(d - col_min, d - m + f, x)
        H = min(d - row_min, d - m + f, y)
        v = corners(d, e, m, A, B, G, H, price)
        def at(z):
            return (e - x - y + z) * v[0] + (x - z) * v[1] + (y - z) * v[2] + z * v[3]
        return (-4 * d**2 * e + 2 * e**2 + 4 * x * y
                + max(at(max(0, x + y - e)), at(y))
                + price * (moment(x, G) + moment(y, H)))

    if bound(top_a, top_b, low, low, 0) < required:
        return True
    for A in range(low, top_a + 1):
        for B in range(low, 1 + min(top_b, e + 1 - A)):
            if all(bound(A, B, A, B, p) >= required for p in (0, d // 2, d, 2 * d)):
                return False
    return True


def check(d, m, Q):
    D = m * d**3 - trace(d, m)
    def upper(k, c, score):
        area = (k * d + m) * d
        assert area > c
        t = (D + score - d**2 * c) // (area - c)
        assert 4 * t <= d**2
        return t

    states = {t: first(d, t, d) for t in range(2, upper(Q, 0, 0) + 1)}
    for k in range(Q - 1, 1, -1):
        old, states = states, {}
        for c, score in old.items():
            u = upper(k, c, score)
            if u < 2:
                continue
            for h in range(max(-u, 2 - 2 * c, -c), u + 1):
                value = score + removal(d, u, h)
                states[c + h] = max(states.get(c + h, value), value)

    count = 0
    for c, score in states.items():
        for e in range(2, upper(1, c, score) + 1):
            for y in range(max(0, e - c), e + 1):
                for x in range(y, e + 1):
                    h = x + y - e
                    f = c + h - m * (d - m)
                    if not 0 <= f <= m**2:
                        continue
                    need = trace(d, m) - ferrers(m)[m**2 - f]
                    loss = removal(d, e, h)
                    if score + loss < need:
                        continue
                    prior = first(d, c, m + e - y) if Q == 2 else score
                    if e > upper(1, c, prior) or prior + loss < need:
                        continue
                    count += 1
                    assert disproved(d, m, e, x, y, f, need - prior), (d, m, Q, c, e, x, y)
    return count


def boundary():
    """The same relaxed comparison does not settle all degree-11 inputs."""
    d, m, c, e, x, y = 11, 4, 11, 22, 22, 22
    h = x + y - e
    f = c + h - m * (d - m)
    need = trace(d, m) - ferrers(m)[m**2 - f]
    score = first(d, c, m + e - y)
    D = m * d**3 - trace(d, m)
    assert c * (2 * d + m) * d <= D
    assert e * ((d + m) * d - c) <= D + score - d**2 * c
    assert score + removal(d, e, h) >= need
    assert (score, need) == (77, 487)
    assert not disproved(d, m, e, x, y, f, 418)
    assert disproved(d, m, e, x, y, f, 419)
    print("boundary (11, 4, 2) excess", score + 418 - need)


def main():
    cases = []
    for d in range(2, 11):
        for m in range(1, d):
            D = m * d**3 - trace(d, m)
            cap = (D - 2 * m * d) // (2 * d**2)
            cases.extend((d, m, q) for q in range(2, cap + 1))
    assert len(cases) == 332
    for label, group in (("degrees 1-10", cases), ("degree 11, side 28", [(11, 6, 2)])):
        tested = sum(check(*p) for p in group)
        print(label, "triples", len(group), "terminal splits", tested, "unresolved", 0)
    boundary()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are active.")
    main()

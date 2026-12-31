"""Count overlaps of constructed winners and check the scope of the reductions."""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions required")


def trace(n, d):
    total = 0
    while d:
        q, r = divmod(n, d)
        total += q*d**4
        n, d = d, r
    return total


@lru_cache(None)
def build(n, d):
    q, r = divmod(n, d)
    rows = []
    for block in range(q-(r != 0)):
        rows.extend([((1 << d)-1) << (block*d)]*d)
    if r:
        mask = (1 << (d+r))-1
        rows.extend((mask ^ row) << ((q-1)*d) for row in build(d+r, r))
    return tuple(rows)


def check(n, d, expected):
    rows = build(n, d)
    assert len(rows) == n and all(row.bit_length() <= n and row.bit_count() == d for row in rows)
    assert all(sum(row >> j & 1 for row in rows) == d for j in range(n))
    assert expected == trace(n, d) == sum((a & b).bit_count()**2 for a in rows for b in rows)
    pairs = [(a & b).bit_count() for i, a in enumerate(rows) for b in rows[:i]]
    cycles = sum(t*(t-1)//2 for t in pairs)
    assert 4*cycles+n*d*(2*d-1) == expected
    q, r = divmod(n, d)
    assert sum(rows.count(a) == d for a in set(rows)) == q-(r != 0)
    return cycles


def main():
    for x in (Q(2, 3), Q(5, 7)):
        assert Q(2, 5) <= 1/x-1 <= Q(1, 2)
        assert 0 <= (3*x-2)/(1-x) <= Q(1, 2)
    for d in range(1, 101):
        for r in range(1, d):
            if 2*d <= 3*r and 7*r <= 5*d:
                s, t = d-r, 3*r-2*d
                assert divmod(d+r, r) == (2, s) and divmod(d, s) == (3, t)
                assert trace(2*d+r, d) == 2*d**4+r**4+2*s**4-t**4+trace(s+t, t)
    for m in range(1, 6):
        for q in range(1, 5):
            cycles = check((10*q+7)*m, 10*m, (10000*q+2566)*m**4)
            if (m, q) == (1, 2):
                assert cycles == 4359
                print("7/10, d=10, n=27, trace 22566, four-cycles", cycles)
    gaps = []
    cases = 0
    for d in range(1, 31):
        for r in range(d):
            if 11*r > 8*d and d-r > 7:
                gaps.append((d, r))
            if d <= 29:
                for q in (1, 2, 3):
                    check(q*d+r, d, q*d**4+trace(d, r))
                    cases += 1
    assert gaps == [(30, 22)] and cases == 1305
    print("PASS 20 scaled examples, 1305 small constructions, first uncovered pair", gaps[0])


if __name__ == "__main__":
    main()

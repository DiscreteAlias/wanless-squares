"""Small direct checks for docs/multi-deletion.md, with no numerical packages."""
from itertools import combinations_with_replacement, product


def pair(cap):
    return [(b, a) for a, b in combinations_with_replacement(range(cap + 1), 2)]


def staircase():
    # Three blocks of size two, followed by a single terminal line.
    # Destination block 1 has no possible incoming edges and is omitted.
    slots = [(r, c) for r in range(6) for c in range(2 * (r // 2), 5)]
    assert len(slots) == 18
    possible = set()
    rows, cols = [0] * 6, [0] * 5
    for i in range(1 << len(slots)):
        if i:
            bit = i & -i
            r, c = slots[bit.bit_length() - 1]
            change = 1 if (i ^ (i >> 1)) & bit else -1
            rows[r] += change
            cols[c] += change
        if (rows[0] >= rows[1] and rows[2] >= rows[3] and rows[4] >= rows[5]
                and cols[0] >= cols[1] and cols[2] >= cols[3]):
            possible.add((tuple(rows), tuple(cols)))

    by_sum = {}
    for a, b, c in product(pair(2), pair(4), range(7)):
        z = a + b + (c,)
        by_sum.setdefault(sum(z), []).append(z)
    tested = feasible = relaxed = 0
    for a, b, c in product(pair(5), pair(3), pair(1)):
        p = a + b + c
        cuts = [(sum(a[:i]) + sum(b[:j]) + sum(c[:k]), i, i+j, i+j+k)
                for i, j, k in product(range(3), repeat=3)]
        for z in by_sum[sum(p)]:
            ok = all(w <= min(i, z[0]) + min(i, z[1]) + min(j, z[2])
                     + min(j, z[3]) + min(k, z[4]) for w, i, j, k in cuts)
            assert ok == ((p, z) in possible)
            tested += 1
            feasible += ok
            relaxed += all(sum(sorted(p, reverse=True)[:i]) <= sum(min(i, t) for t in z)
                           for i in range(1, 7))
    assert feasible == len(possible) < relaxed
    print("staircase", 1 << len(slots), tested, relaxed, feasible)


def trace(rows):
    return sum((a & b).bit_count() ** 2 for a in rows for b in rows)


def repair():
    # All matrices on side 4 with degrees <=3 and shortage <=3.
    d = 3
    lines = range(4)
    direct = switched = total = 0
    for M in product(range(15), repeat=4):
        c = 12 - sum(a.bit_count() for a in M)
        if not 1 <= c <= d:
            continue
        columns = [sum((a >> j) & 1 for a in M) for j in lines]
        if max(columns) > d:
            continue
        total += 1
        e = 9 - max(sum((M[i] & ~(1 << j)).bit_count() for i in lines if i != k)
                    for j, k in product(lines, repeat=2))
        pairs = [(i, j) for i, j in product(lines, repeat=2)
                 if M[i].bit_count() < d and columns[j] < d]
        absent = [(i, j) for i, j in pairs if not M[i] & (1 << j)]
        changes = []
        if absent:
            for i, j in absent:
                T = list(M)
                T[i] |= 1 << j
                changes.append(T)
            direct += len(changes)
        else:
            for i, j in pairs:
                for k, l in product(lines, repeat=2):
                    if M[k] & (1 << j) or M[i] & (1 << l) or not M[k] & (1 << l):
                        continue
                    T = list(M)
                    T[k] ^= (1 << j) | (1 << l)
                    T[i] |= 1 << l
                    changes.append(T)
            switched += len(changes)
        assert changes
        for T in changes:
            assert sum(a.bit_count() for a in T) == 13 - c
            assert max(a.bit_count() for a in T) <= d
            assert all(sum((a >> j) & 1 for a in T) <= d for j in lines)
            assert trace(T) - trace(M) >= 1 + 4 * (d - c) - 4 * max(0, 4 - e)
    print("repair", total, direct, switched)


def construction(n, d):
    if n == d:
        return [2**d - 1] * d
    if n >= 2*d:
        return [2**d - 1] * d + [a << d for a in construction(n-d, d)]
    return [(2**n - 1) ^ a for a in construction(n, n-d)]


def examples():
    total = 0
    for d in range(6, 45):
        for q in (1, 2, 4):
            m = d - 5
            n = q*d + m
            M = construction(n, d)
            assert all(a.bit_count() == d for a in M)
            assert all(sum((a >> j) & 1 for a in M) == d for j in range(n))
            assert sum(M.count(a) == d for a in M) == (q-1)*d
            R = 625*(d//5 - 1) + (0, 5, 34, 99, 260)[d % 5]
            assert trace(M) == q*d**4 + m**4 + R
            total += 1
    print("constructions", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    staircase()
    repair()
    examples()

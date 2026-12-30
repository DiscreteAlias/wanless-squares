"""Direct controls for the shortfall-four proof, independent of deletion scores."""
from itertools import product
from math import comb


def check(condition):
    if not condition:
        raise ValueError("shortfall-four control failed")


def slack():
    # All ordered pairs (hole matrix F, crossing matrix X) of size 3 by 3
    # with crossing row degrees dominated by hole row degrees.
    choices = [(u, v) for u, v in product(range(8), repeat=2)
               if u.bit_count() >= v.bit_count()]
    total = stronger = tight = 0
    for rows in product(choices, repeat=3):
        holes, cross = zip(*rows)
        B = [7 ^ u for u in holes]
        b = [sum(u >> j & 1 for u in holes) for j in range(3)]
        direct = old = new = 0
        for z in range(3):
            neighbors = [i for i in range(3) if cross[i] >> z & 1]
            g = len(neighbors)
            for i in neighbors:
                direct += sum((B[i] & B[k]).bit_count() for k in neighbors)
                old += B[i].bit_count()*g
                new += B[i].bit_count()*g
                for j in range(3):
                    if holes[i] >> j & 1:
                        old -= g-b[j]
                        new -= max(0, g-b[j])
        check(direct <= new <= old)
        total += 1
        stronger += new < old
        tight += direct == new < old
    print("Block pairs, strict improvements, tight improvements", total, stronger, tight)
    check((total, stronger, tight) == (74088, 66084, 40218))


def candidate(n, d):
    if n == d:
        return [(1 << d)-1]*n
    if n < 2*d:
        return [((1 << n)-1) ^ v for v in candidate(n, n-d)]
    return [(1 << d)-1]*d + [v << d for v in candidate(n-d, d)]


def count():
    tested = 0
    for d, q in product(range(5, 89), (1, 2)):
        n = (q+1)*d-4
        rows = candidate(n, d)
        check(len(rows) == n)
        check(all(row.bit_count() == d and row >> n == 0 for row in rows))
        check(all(sum(row >> j & 1 for row in rows) == d for j in range(n)))
        squares = sum(comb((row & other).bit_count(), 2)
                      for i, row in enumerate(rows) for other in rows[:i])
        bonus = (d//4-1)*256+(0, 4, 32, 84)[d % 4]
        check(4*squares+n*d*(2*d-1) == q*d**4+(d-4)**4+bonus)
        check(sum(rows.count(row) == d for row in rows) == d*(q-1))
        tested += 1
    print("Both shores, square counts and complete blocks", tested)


if __name__ == "__main__":
    slack()
    count()

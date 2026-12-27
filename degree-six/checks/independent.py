"""Independent integer checks for the degree-six proof. Requires Python 3.9+."""
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def rate(sender, receiver, k):
    # Per ordered pair of rows. Only the rate table is borrowed from the proof.
    if sender > 2:
        return 0
    return {(3, 5): 12, (4, 4): 8, (4, 5): 27 if sender == 1 else 20,
            (5, 2): 8, (5, 3): 28, (5, 4): 56}.get((receiver, k), 0)


def transfer(s):
    # q lists the unfilled capacities of the pivot's six columns.
    @cache
    def minimum(q):
        if not q[0]:
            return 0
        best = None
        for k in range(1, 6):
            for rest in combinations(range(1, 6), k - 1):
                columns = (0,) + rest
                for t in range(1, 1 + min(q[j] for j in columns)):
                    if k == 5 and 5 in (s, t):
                        continue
                    new = list(q)
                    for j in columns:
                        new[j] -= t
                    value = t * (6 * k * (6-k) + rate(t, s, k) - rate(s, t, k))
                    value += minimum(tuple(sorted(new, reverse=True)))
                    if best is None or value < best:
                        best = value
        assert best is not None
        return best
    result = minimum((6-s,) * 6)
    return result, minimum.cache_info().currsize


def profiles(n, d, target):
    # Multisets of all contacts with a minimum-cost pivot, including itself.
    for s in range(1, d):
        for k in range(1, min(n-s, target // (n*(d-1))) + 1):
            for v in combinations_with_replacement(range(1, d), k):
                if sum(v) == d*(d-s) and n*sum(x*(d-x) for x in v) <= target:
                    yield (0,)*(n-s-k) + v + (d,)*s


def row_bound(n, d, x, profile):
    # Every actual row gives an admissible path, even if other paths cannot
    # extend to a common matrix. State records totals inside/outside pivot.
    remaining = list(profile)
    remaining.remove(x)
    A, B = (d-1)*x, (d-1)*(d-x)
    best = {(0, 0): 0}
    for y in remaining:
        new = {}
        for a in range(max(0, x+y-d), min(x, y) + 1):
            for b in range(max(0, 3*d-n-x-y), d-max(x, y) + 1):
                c = a+b
                delta = c*(d-c) + 2*c*((y == 0) - (x == 0))
                for (u, v), old in best.items():
                    key = u+a, v+b
                    if u+a <= A and v+b <= B:
                        if key not in new or new[key] > old+delta:
                            new[key] = old+delta
        best = new
    return best[A, B]


def corner():
    # Independent bound using the multiplicities of the exterior columns of Y.
    lower = []
    for k in range(1, 7):
        for parts in combinations_with_replacement(range(1, 7), k):
            if sum(parts) != 6:
                continue
            X = sum(b*(6-b) for b in parts)
            b = max(parts)
            correction = (3+b) * max(0, 18-4*(6-b))
            lower.append(534 + 15*X + correction)
    assert len(lower) == 11 and min(lower) == 696
    return min(lower)


def exceptional(n, d, target):
    values = []
    for p in profiles(n, d, target):
        bounds = {x: row_bound(n, d, x, p) for x in set(p)}
        value = sum(bounds[x] for x in p)
        if value <= target:
            assert (n, d, value) == (16, 6, 570)
            assert p == (0,)*9 + (5,)*6 + (6,)
            value = corner()
        values.append(value)
    assert min(values) > target
    return len(values), min(values)


def candidate(n, k):
    if k == 0:
        return [set() for _ in range(n)]
    if n >= 2*k:
        return [set(range(k))]*k + [{j+k for j in r} for r in candidate(n-k, k)]
    return [set(range(n))-r for r in candidate(n, n-k)]


def regular(A):
    n = len(A)
    return (all(len(r) == 6 for r in A)
            and all(sum(j in r for r in A) == 6 for j in range(n)))


def squares(A):
    return sum(comb(len(r & s), 2) for r, s in combinations(A, 2))


def candidates():
    H = []
    for n in range(6, 18):
        A = candidate(n, 6)
        assert regular(A)
        cost = sum(len(r & s) * (6-len(r & s)) for r in A for s in A)
        assert cost + 4*squares(A) == 150*n
        if n < 12:
            H.append(cost)
        else:
            assert H[n % 6] == cost
    assert H == [0, 210, 384, 486, 576, 450]
    print('Candidate tail cost', H, 'square counts', [squares(candidate(n,6)) for n in range(6,12)])
    gaps = [80*n - 3*H[n % 6] for n in range(12, 18)]
    assert gaps == [960, 410, -32, -258, -448, 10]
    print('First transfer margins at n=12..17', gaps)



def residual_table():
    # Separate cross-check of the longer reduction. Count partial digits
    # by frequency. The cap 36 and minimum fee 5 allow at most seven.
    partial = []
    for f in product(range(8), repeat=5):
        if sum(f) > 7:
            continue
        p = [k for k, count in enumerate(f,1) for _ in range(count)]
        m = sum(q*(6-q) for q in p)
        if 6 <= sum(p) <= 30 and sum(p) % 6 == 0 and m <= 36:
            partial.append((p, m, 6-sum(p)//6))
    assert (len(partial), min(m for _,m,_ in partial), max(len(p) for p,_,_ in partial)) == (43,10,6)
    residual, free, near = set(), set(), []
    for n in range(13, 58):
        H = (0,210,384,486,576,450)[n % 6]
        values = []
        for p, m, g in partial:
            if n*m > H:
                continue
            z, k = n-g-len(p), max(18-n,0)
            L = [6*(6-q)-sum(min(6-i,6-q) for i in p) for q in p]
            K = [5*z if q==1 and n<=16 else q*l for q,l in zip(p,L)]
            Y = sum(max(m,g*q*(6-q)+v) for q,v in zip(p,K))
            Z = max(z*m, 6*k*z*(z-6)+k*sum(L)+sum(K))
            bound = g*m+Y+Z
            if n < 18:
                if n != 16 or p != [5]*6:
                    values.append(bound)
            elif bound <= H:
                residual.add(n)
                if (g,p) != (5,[1,5]):
                    free.add(n)
        if n < 18:
            near.append(min(values))
    assert near == [340,472,498,584,456]
    assert sorted(residual) == [20,21,22,23,26,27,28,29,33,34,35,39,40,46]
    assert sorted(free) == [21,22,28]
    print('Local table minima excluding 16 corner', near)
    print('Residual and potential nonchain orders', sorted(residual), sorted(free))


def small_chains():
    # Normalize the chain by independent row and column permutations.
    # The six rows of the prospective block come first. Column x=5, y=6.
    P = set(range(6))
    first = [P]*5 + [(P-{5}) | {6}]
    yield first + [{5, 7, 8, 9, 10, 11}] + [set(range(6, 12))]*5
    T = set(range(6, 13))
    for missed in combinations(sorted(T), 2):
        # b is row 6. Exterior column 6 has two vacancies in the seven
        # exterior rows, other exterior columns one vacancy each.
        unused = [6, *sorted(T)]
        for j in missed:
            unused.remove(j)
        for assignment in sorted(set(permutations(unused))):
            yield first + [(T-set(missed)) | {5}] + [T-{j} for j in assignment]


def surgery_tests():
    totals = {}
    for A in small_chains():
        n = len(A)
        assert regular(A) and max(A.count(r) for r in A) < 6
        old = squares(A)
        gap = A.copy()
        gap[5] = gap[5]-{6}
        gap[6] = gap[6]-{5}
        assert squares(gap) == old
        occupied = 6 in gap[6]
        key = n, occupied
        tally = totals.setdefault(key, [0, 0, None])
        tally[0] += 1
        if occupied:
            choices = [(u,v) for u in range(7,n) if 6 not in gap[u]
                       for v in gap[u]-gap[6]]
        else:
            choices = [None]
        assert choices
        for move in choices:
            M = gap.copy()
            if move is None:
                M[6] = M[6] | {6}
            else:
                u, v = move
                M[u] = M[u] - {v} | {6}
                M[6] = M[6] | {v}
            M[5] = M[5] | {5}
            gain = squares(M)-old
            assert regular(M) and M[:6] == [set(range(6))]*6 and gain >= 1
            tally[1] += 1
            if tally[2] is None or gain < tally[2]:
                tally[2] = gain
    print('Surgery (n, occupied) -> [normalized inputs, patches, min gain]', totals)
    assert sum(v[0] for v in totals.values()) == 9721
    assert sum(v[1] for v in totals.values()) == 25921

    # An occupied example attaining equality in the local +1 gain.
    P, S, T = [set(range(i,i+6)) for i in (0, 6, 12)]
    M = ([P]*5 + [P-{5}|{12}] + [S]*5 + [S-{11}|{13},
            T-{13}|{5}, T-{12}|{11}] + [T]*4)
    assert regular(M) and max(M.count(r) for r in M) < 6
    counts = [squares(M)]
    for i, j in [(5,12), (12,5), (6,6), (6,12), (12,6), (5,5)]:
        M[i] = M[i] ^ {j}
        counts.append(squares(M))
    assert regular(M) and M[:6] == [P]*6
    assert counts == [576, 576, 576, 552, 552, 552, 577]
    print('Tight n=18 patch', counts)


if __name__ == '__main__':
    candidates()
    results = [transfer(s) for s in range(1, 6)]
    print('Transfer (minimum, states)', results)
    assert [v for v, _ in results] == [160, 160, 180, 160, 160]
    print('Corner lower bound', corner())
    for case in [(10,4,96), (11,5,120), (13,6,210), (14,6,384),
                 (15,6,486), (16,6,576), (17,6,450)]:
        print('(n,d,target)', case, '(profiles, lower bound)', exceptional(*case))
    residual_table()
    surgery_tests()

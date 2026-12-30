"""Controls for docs/deficiency-growth.md, independent of the shortfall code."""
from itertools import combinations
from fractions import Fraction as Q


def trace(rows):
    return sum((a & b).bit_count()**2 for a in rows for b in rows)


def construction(n, d):
    return (n//d)*d**4 + construction(d, n % d) if d else 0


def score_checks():
    def phi(x):
        v = min(x, Q(2, 11))
        return 2*v*v + Q(16, 3)*v**3 + Q(152, 121)*(x-v)

    assert Q(9, 44) < Q(16, 27)**3
    assert phi(Q(2, 11))*Q(11, 2) >= Q(60, 121)
    grid = [Q(i, 440) for i in range(161)]
    count = 0
    for a in grid:
        for b in grid:
            h = b-a
            t = min(Q(2, 11), a+b)
            if abs(h) > t:
                continue
            if h > 0:
                assert (2*b*b+Q(16, 3)*b**3 - 2*a*a-Q(16, 3)*a**3 ==
                        (2*(a+b)+4*(a+b)**2)*h+Q(4, 3)*h**3)
            E = min((2*t+4*t*t)*h, 2*(1-t)*h)
            assert E <= min(phi(b)-phi(a), Q(60, 121)*h)
            count += 1
    print("Signed transitions", count)


def growth_checks():
    # These identities test the construction, without assuming optimality.
    singles = multiple = 0
    for d in range(2, 101):
        for j in range((d+1)//2, d):
            p = d-j
            assert construction(d+j, d) == d**4+j**4-p**4+construction(d, p)
            assert construction(d, p)-construction(d, p-1) <= d*(2*p-1)**2
            step = (j+1)**4-j**4+p**4-(p-1)**4-d*(2*p-1)**2
            assert step == 2*d*(2*j+1)*(2*j+1-d)+d
            assert construction(d+j+1, d)-construction(d+j, d) >= step
            singles += 1
            total = 0
            for m in range(j+1, d):
                total += 2*d*(2*m-1)*(2*m-1-d)+d
                k = m-j
                assert 3*total == k*d*(12*j*(2*j-d)+3*(8*j-2*d)*k+8*k*k+1)
                assert construction(d+m, d)-construction(d+j, d) >= total
                if 4*j >= 3*d:
                    assert 6*total > k*d*(9*d*d+12*k*d+32*k*k)
                multiple += 1
    print("Order increments", singles, "combined comparisons", multiple)


def trimming_checks():
    # Enumerate the actual optima on sides at most three for the repair test.
    opt = {}
    for n in range(1, 4):
        for value in range(1 << (n*n)):
            rows = [(value >> (n*i)) & ((1 << n)-1) for i in range(n)]
            degrees = set(r.bit_count() for r in rows)
            degrees.update(sum((r >> i) & 1 for r in rows) for i in range(n))
            if len(degrees) == 1:
                d, = degrees
                opt[n, d] = max(opt.get((n, d), 0), trace(rows))
    count = improved = 0
    for v in range(1 << 16):
        rows = [(v >> (4*i)) & 15 for i in range(4)]
        r = [x.bit_count() for x in rows]
        t = [sum((x >> i) & 1 for x in rows) for i in range(4)]
        for d in range(max(2, *r, *t), 4):
            c = 4*d-sum(r)
            blocks = list(combinations(range(4), d))
            e = d*d-max(sum((rows[i] >> j) & 1 for i in I for j in J)
                        for I in blocks for J in blocks)
            start = trace(rows)
            for k in range(1, 5-d):
                sets = list(combinations(range(4), k))
                for I in sets:
                    for J in sets:
                        rr = [r[i] for i in I] + [t[j] for j in J]
                        mask = 15-sum(1 << j for j in J)
                        short = [x & mask for i, x in enumerate(rows) if i not in I]
                        z = c-k*d+sum(rr)
                        a = (4-k)*d-sum(x.bit_count() for x in short)
                        assert a == z-sum((rows[i] >> j) & 1 for i in I for j in J)
                        assert 0 <= a <= z
                        after = trace(short)
                        assert start-after <= (2*d-1)*sum(x*x for x in rr)
                        cost = 4*d*d*z
                        if z <= d:
                            cost = max(j*(4*max(0, (d-1)**2-e+2*j-2)-4*(d-j)-1)
                                       for j in range(z+1))
                            improved += cost < 4*d*d*z
                        assert after <= opt[4-k, d]+cost
                        count += 1
    print("Trims", count, "strict cost improvements", improved)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    score_checks()
    trimming_checks()
    growth_checks()

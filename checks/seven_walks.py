"""Check the extra shortfall-seven comparisons on a supplied 15-field list.

Usage: python3 -I -B seven_walks.py [input-file]
The checker recomputes the old and new terminal scores. The earlier scores
and the completeness of the input list are separate numerical premises.
"""
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path


def F(n, k):
    return (n // k) * k**4 + F(k, n % k) if k else 0


def pack(n, cap):
    if not n:
        return 0
    assert cap > 0
    return sum(min(i, cap)**2 for i in range(n, 0, -cap))


def balanced(n, m):
    q, r = divmod(n, m)
    return (m-r)*q*q + r*(q+1)**2


def restoration(n):
    assert n >= 0
    return (n + 1)**2 // 4


@lru_cache(None)
def first_corner(d):
    # The two exterior degrees sum to at most d+14 in this branch.
    e0 = d*d // 4 - 2

    def w(a, b, g):
        outside = min(a*(d-g), d*d-e0)
        return (2*d-a)*g + 2*outside - 2*a*max(g-b, 0)

    return max(2*d*(a+b) - 7*a*b + w(a, b, g) + w(b, a, l)
               for a in range(1, d) for b in range(1, d)
               for g in range(1, d-b+1) for l in range(1, d-a+1)
               if g+l <= d+14)


@lru_cache(None)
def line(d, s, a, b, p, cap, price, k):
    if p == 0:
        return 0
    assert cap >= 1
    return max(2*(d-a)*g + p*(2*min(d-s, d-g)+g)
               - 2*a*max(0, g-b) - price*g
               - k*max(0, s+1-a)*max(0, g-s)
               for g in range(1, cap+1))


@lru_cache(32)
def incidences(d, s, e, A, B, P, Q, G, L, price, kx, ky):
    # P and Q are the two forward caps, prior to the local hole counts.
    assert A+B <= e+1
    terms = []
    for a in range(1, A+1):
        for b in range(1, B+1):
            v = 2*d*(a+b) - 4*a*b + min(e, a*b)
            w = line(d, s, a, b, min(a, P), min(G, e+1-a), price, kx)
            t = line(d, s, b, a, min(b, Q), min(L, e+1-b), price, ky)
            terms.append((a, b, v, v+w, v+t, v+w+t-4*a*b))
    return terms


@lru_cache(None)
def corners(d, s, e, A, B, P, Q, G, L, price, nu, kx, ky):
    off, row, col, both = [], [], [], []
    terms = incidences(d, s, e, A, B, P, Q, G, L, price, kx, ky)
    for a, b, v, w, t, u in terms:
        charge = nu//a + nu//b
        off.append(v-charge)
        row.append(w-charge)
        col.append(t-charge)
        both.append(u-charge)
    return max(off), max(row), max(col), max(both)


def compare(fields):
    d, s, q, c, e, h, f, x, A, B, prior, gap, need, revised, remaining = fields
    m, y = d-s, e+h-x
    assert 0 < s < d and q in (2, 3) and c >= 0
    assert 0 <= f == c+h-s*m <= m*m and 2 <= e <= d*d
    assert max(0, e-c) <= y <= x <= min(e, s*m+f)
    assert (e+d-1)//d <= min(A, B) and A+B <= e+1
    assert A <= min(d-(y+m-1)//m, m+e-x)
    assert B <= min(d-(x+m-1)//m, m+e-y)
    loss = m**4 - (m*m-f)**2
    loss = max(loss, f*(4*m*m-2*m*(f+1)+f))
    assert need == F(d, m)-m**4+loss
    assert gap >= 0 and revised <= prior and remaining == gap+revised-prior
    G, L = min(d-B, x, s+f), min(d-A, y, s+f)
    P, Q = min(A, m, x), min(B, m, y)
    moments = min(pack(x, G), s*x+G*f) + min(pack(y, L), s*y+L*f)

    def score(price, nu, mixed=False, kx=0, ky=0):
        assert 0 <= kx+ky <= 4 and not (mixed and kx+ky)
        # For a negative price the restoring term uses a lower bound.
        cost = price*(moments if price >= 0 else balanced(x, m) + balanced(y, m))
        if mixed:
            assert price >= 0
            # Only pairs with the internal cell present count as a new loss.
            peak = max(price*(g+l) - 4*max(0, g*l-min(e, A*g, B*l))
                       for g in range(G+1) for l in range(L+1))
            cost = min(cost, price*s*(x+y)+f*peak)
        cost += kx*G*restoration(s*m+f-y) + ky*L*restoration(s*m+f-x)
        v, w, t, u = corners(d, s, e, A, B, P, Q, G, L, price, nu, kx, ky)
        # Integer endpoints suffice for an affine function of the overlap.
        value = max((z-h)*v + (x-z)*w + (y-z)*t + z*u
                    for z in range(max(0, h), y+1))
        return value + 2*d*nu + cost + 4*x*y + 2*e*e - 4*d*d*e

    initial = min(score(price, k*d) for price in (0, d//2, d, 2*d)
                  for k in (0, 1, 2, 3, 4, 6, 8, 12))
    assert initial+prior-need == gap
    if remaining < 0:
        return {"Prior": remaining}
    if f == 0:
        return {"Full": revised + score(-2*d, 0) - need}
    if c == 5:
        directional = min(score(0, 0, kx=2, ky=2),
                          score(0, 3*d, kx=2, ky=2),
                          score(0, 4*d, kx=0, ky=4))
        return {"Edge": revised + directional - need}

    terminal = min(initial, score(d//2, 2*d, mixed=True), score(d, 2*d, mixed=True))
    if revised+terminal < need:
        return {"Hole": revised + terminal - need}

    # The following two alternatives cover every minimum-degree sum.
    assert q == 2 and s == 7 and 17 <= d <= 20
    assert c in (d-1, d) and e >= d*d//4 - 2
    u = d-15
    paired = c*(-4*d*d + 6*c + first_corner(d))
    # Delete the two lines of smallest degree, then repair. Maximize over
    # every possible remaining deficiency, including zero.
    assert 0 <= c-d+u <= d and 1 <= m-1 <= 16
    cost = max(k*(4*max(0, (d-1)**2-e+2*(k-1)) - 4*(d-k) - 1)
               for k in range(c-d+u+1))
    trim = revised + F(d, m-1)-F(d, m) + cost + (2*d-1)*(1+(u-1)**2)
    return {"Trim": trim, "Spread": paired + terminal - need}


def run(lines):
    results = defaultdict(list)
    seen = set()
    for line_no, text in enumerate(lines, 1):
        fields = tuple(map(int, text.split()))
        assert len(fields) == 15 and fields not in seen, (line_no, fields)
        seen.add(fields)
        for method, value in compare(fields).items():
            assert value < 0, (line_no, fields, method, value)
            results[method].append((value, fields[:10]))
    assert seen
    print("checked rows", len(seen))
    for method, rows in sorted(results.items()):
        worst = max(v for v, _ in rows)
        cases = sorted({r for v, r in rows if v == worst})
        print(method, len(rows), "maximum", worst, "distinct maxima", len(cases))
        for case in cases:
            print(" ", *case)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    if len(sys.argv) == 1:
        run(sys.stdin)
    elif len(sys.argv) == 2:
        with Path(sys.argv[1]).open(encoding="ascii") as table:
            run(table)
    else:
        raise SystemExit("usage: seven_walks.py [input-file]")

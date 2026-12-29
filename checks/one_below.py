"""Exact finite inequalities for the first block, and separate direct controls."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def verify(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def line(d, e, i, j):
    # (2 - (3 + I_a) a) times d, for a=i/d.
    coeff = 2*d - (3 + (2*i <= d))*i
    return coeff * (min(e, d-j) if coeff >= 0 else 1)


def twice(d, e, i, j):
    # Maximum of 2 d^2 F in the two exterior degrees.
    return (-4*d*d+4*d*(i+j)+6*e + line(d, e, i, j) + line(d, e, j, i)
            - (7 - (2*i <= d) - (2*j <= d))*i*j)


def finite():
    count = cases = 0
    worst = None
    for d in range(4, 100):
        m = 3*(d-1)**2 // (2*d-1)
        for e in range(1, d-1):
            peak = max(twice(d, e, i, j)
                       for i in range(1, e+1) for j in range(1, e+2-i))
            value = d*d*(e*peak-d+1) + (2*d*d+4*m)*m*(d-1-e)
            verify(value < 0, (d, e, peak, value))
            if worst is None or value > worst[0]:
                worst = value, d, e
            cases += 1
            count += e*(e+1)//2
    print("First removal:", cases, "hole counts,", count, "ordered degree pairs")
    print("Greatest cleared comparison, degree, holes:", *worst)


def fractional():
    # Direct reading of the normalized expression at all four endpoints.
    for d in range(4, 17):
        for e in range(1, d-1):
            for i in range(1, e+1):
                for j in range(1, e+2-i):
                    a, b, t = Q(i, d), Q(j, d), Q(e, d*d)
                    ca, cb = (2 if 2*a <= 1 else Q(3, 2)), (2 if 2*b <= 1 else Q(3, 2))
                    def F(g, l):
                        return (-2+2*(a+b)+(1-ca*a)*g+(1-cb*b)*l+3*t
                                -(Q(7, 2)-Q(int(2*a <= 1)+int(2*b <= 1), 2))*a*b)
                    choices = product((Q(1, d), min(Q(e, d), 1-b)),
                                      (Q(1, d), min(Q(e, d), 1-a)))
                    verify(max(F(g, l) for g, l in choices)*2*d*d == twice(d, e, i, j),
                           (d, e, i, j))
    print("Normalized cross-check passed through degree 16")


def scalar():
    # A grid control on the analytic quarter-removal proof.
    grid = [Q(j, 16) for j in range(17)]
    checked = 0
    for t in grid[:5]:
        def c(a):
            return 1 if 2*a <= 1 else (1+t)*(1-a)

        def R(a, b):
            if 2*a <= 1:
                return a+(1-2*a)*max(t, b)-a*b/2
            return 1-a-max(0, 1-3*a/2)*(1-max(t, b))
        for a, b, r, s in product(grid, grid, (0, 1), (0, 1)):
            L = (2*(1-a)*(1-b)+2*a*b-min(t, a*b)
                 + 2*r*c(a)*(R(a, b)-2*t+s*a*b)
                 + 2*s*c(b)*(R(b, a)-2*t+r*a*b))
            verify(L >= max(0, (2-4*t-4*t*t)*(r+s-1)), (a, b, t, r, s))
            checked += 1
    print("Quarter-removal scalar controls:", checked)


def construction():
    count = 0
    for d in range(2, 33):
        for q in range(1, 10):
            full = (1 << d)-1
            rows = [full << (d*k) for k in range(q-1) for _ in range(d)]
            shift = d*(q-1)
            right = ((1 << (d-1))-1) << d
            rows.extend((right | (1 << j)) << shift for j in range(d))
            rows.extend([full << shift]*(d-1))
            n = (q+1)*d-1
            verify(len(rows) == n and all(x.bit_count() == d for x in rows), (q, d))
            verify(all(sum((x >> j) & 1 for x in rows) == d for j in range(n)), (q, d))
            S = sum(comb((x & y).bit_count(), 2)
                    for i, x in enumerate(rows) for y in rows[:i])
            verify(4*S+n*d*(2*d-1) == q*d**4+(d-1)**4+d-1, (q, d, S))
            count += 1
    print("Endpoint constructions:", count)


if __name__ == "__main__":
    finite()
    fractional()
    scalar()
    construction()

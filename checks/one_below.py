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


def residual():
    count = 0
    for k in range(3, 201):
        for e in range(1, (k*k-1)//(2*k+1)+1):
            overlap = (k-1)*((k+1)*k*k-2*k*e+e*e) + k*(k+1+e+e*e)
            loss = k**4+2*e**2+Q(4*e**3, k*k)
            delta = overlap + loss - (2*k**4+k)
            verify(delta == e*((2*k+1)*e+Q(4*e*e, k*k)-2*k*k+3*k) < 0, (k, e))
            count += 1
    print("Complementary equality controls:", count)


def crossing():
    # Maximize j independently at each orientation under all three caps.
    # Degree grid 1/m, and multiply the crossing inequality by 2m^2.
    m = 36
    count = 0

    def best(a, b, A):
        return max(2*m*c + (2*m-2*a-c)*g for c in range(a+1)
                   for g in range(min(A-c, m-b)+1))

    for A in range(m+1):
        for a in range(A+1):
            for b in range(A+1-a):
                left = 2*m*(a+b)-3*a*b+best(a, b, A)+best(b, a, A)
                verify(left <= 2*m*(m+A), (a, b, A, left))
                count += 1
    print("Crossing degree triples:", count)


def shortfall():
    count = larger = 0
    for d in range(8, 161):
        for s in range(2, d//4+1):
            u = Q(s, d)
            v = 1-u
            D = v-v**4
            Z = D/(1+v)
            price = (2+4*Z)*Z
            verify(Z < Q(1, 4) and price+Z < 1, (s, d))
            upper = d*D/(3*s-u)
            verify(upper <= v, (s, d))
            if 5*s > d:
                for y in (Q(1, 5), Q(d-1, 2*d)):
                    verify(4*y*(d-1-(d+1)*y) >= Q(d, 2), (s, d, y))
                verify(D < u*(2-Q(1, 2*d)), (s, d))
                larger += 1
                continue
            L = 1-Q(8, 5)*u
            verify(upper <= L and price < v*v and 2*u < L, (s, d))
            verify(Q(29, 10) <= price/u <= Q(17, 5), (s, d))
            for w in (0, Q(1, s), Q(1, 2)):
                for y, choices in ((u, (0, 1, 2)), (2*u, (2, 3)), (L, (0, 1, 3))):
                    A = y+u*w
                    t = y*u*w
                    x = A+t
                    loss = (4-2*x-price, 4-4*x, 4-6*x+price, 2-2*A-6*t+price)
                    for i in choices:
                        verify((1+w)*y*loss[i] > price*v, (s, d, w, y, i))
                        count += 1
    print("Shortfall endpoint controls:", count, "and larger-shortfall cases:", larger)


if __name__ == "__main__":
    finite()
    fractional()
    scalar()
    construction()
    residual()
    crossing()
    shortfall()

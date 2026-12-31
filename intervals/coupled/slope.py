"""Exact scalar certificate for the deletion price. Requires SymPy."""
from itertools import product
from math import comb
from sympy import Poly, QQ, Rational as Q, symbols

u, v, w = symbols("u v w")


def pay(a, b, i, j, t):
    m = t if j == 0 else b
    if i < 2 and j <= 2:
        return [1-a-(1-Q(5, 2)*a)*(1-m)-a*b, Q(1, 2)-a/4]
    return [1-a-(1-Q(3, 2)*a)*(1-m) if i <= 3 else 1-a]


def coefficients(poly):
    f = Poly(poly, u, v, w, domain=QQ)
    degrees = tuple(max(0, i) for i in f.degree_list())
    result = {}
    terms = f.terms()
    for ijk in product(*(range(n+1) for n in degrees)):
        s = 0
        for powers, coef in terms:
            for k, p, n in zip(ijk, powers, degrees):
                coef *= Q(comb(k, p), comb(n, p))
            s += coef
        result[ijk] = s
    return result


def halve(net, axis):
    n = max(p[axis] for p in net)
    left, right = {}, {}
    for p in net:
        if p[axis]:
            continue
        keys = [p[:axis]+(i,)+p[axis+1:] for i in range(n+1)]
        vals = [net[k] for k in keys]
        for i in range(n+1):
            left[keys[i]], right[keys[n-i]] = vals[0], vals[-1]
            vals = [(a+b)/2 for a, b in zip(vals, vals[1:])]
    return left, right


def prove(nets, path=""):
    for net in nets:
        if min(net.values()) >= 0:
            return 1
    if len(path) >= 32:
        raise ValueError((path, [float(min(f.values())) for f in nets]))
    children = zip(*(halve(f, len(path) % 3) for f in nets))
    return sum(prove(n, path+str(i)) for i, n in enumerate(children))


def check(limit, rate):
    t = limit*w
    cuts = [0, t, Q(2, 5), Q(1, 2), Q(2, 3), 1]
    leaves = 0
    for i, j, s in product(range(5), range(5), range(2)):
        a = cuts[i]+u*(cuts[i+1]-cuts[i])
        b = cuts[j]+v*(cuts[j+1]-cuts[j])
        ca = 1 if i <= 2 else 1-a
        cb = 1 if j <= 2 else 1-b
        for ra, rb in product(pay(a, b, i, j, t), pay(b, a, j, i, t) if s else [0]):
            diff = (2*(1-a)*(1-b)+2*a*b + 2*ca*(ra-2*t+s*a*b)
                    + 2*s*cb*(rb-2*t+a*b) - (2-(2+rate)*t)*s)
            beta = Q(11, 40)
            # Either bound on the minimum suffices, independently on each patch.
            leaves += prove([coefficients(a*b*(diff-cap)-beta*t*(2*a*b-t*(a+b)))
                             for cap in (t, a*b)])
    print(f"PASS deletion slope {rate} through {limit}, {leaves} patches")


if __name__ == "__main__":
    check(Q(27, 250), Q(17, 10))
    check(Q(1, 8), Q(7, 4))

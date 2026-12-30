"""Check the two cut estimates and test the mixed trace bound directly."""
from fractions import Fraction as Q
from itertools import permutations, product


def require(ok):
    if not ok:
        raise ArithmeticError("cut descent failed")


def estimates():
    d = Q(".001")
    lo, hi = Q(1, 3), Q(3, 5)
    L = 1-hi-hi**2
    w = 1-lo/2
    gamma = Q("1.005")
    rho = Q(".82")
    xi = (gamma-rho)/2
    require(xi+w < gamma)
    require(w/2*(6+1/w) == 3)
    require(4*(gamma-L+Q("5.5")*d+11*d) < 4)
    # The strict upper bound common to both endpoints comes from (4) and (5).
    factor = (Q("2.17")*rho+(Q("1.04")*rho+w)*Q("7.43")
              +rho*Q(60, 7)+Q("1.10")+Q(".5")+Q("2.5")+2)
    require(factor < 30)
    for j in (0, 3):
        gap = 1+L-gamma+(1-rho)*j-30*d*(1+j)**2
        print("Fixed-size gap", j, gap)
        require(gap > 0)
    require(gamma/w == Q("1.206"))
    require(gamma/w/2 == Q(".603"))
    p = 5*d
    v = lo-p
    w = Q(".836")
    require(1-v/2 < w and Q("1.2")*w < gamma)
    require(Q(".8") < w and gamma-w == Q(".169"))
    require(w*(1/(gamma-w)+1/w) < 6)
    require(4*(gamma-L+Q("8.5")*d)+Q(".02") < 4)
    cost = Q("1.1")*2*p+p/2+p/Q(".9")+Q("8.5")*d
    require(cost < Q(".028") < min(1+L-gamma-Q(".005"), Q(".1")))
    require(4*v*v-p > Q(".425"))
    require(Q(".425")*(2*p+d) < Q(".02"))
    require(cost == Q(31, 1125))
    require(Q(11, 19)+Q(1, 400) < Q(7, 12))
    require(5*Q(1, 2000) == Q(1, 400))
    require(1/Q(11, 19)-1 == Q(8, 11) and 1/Q(7, 12)-1 == Q(5, 7))
    print("Moved-size cost", cost, "quadratic growth factor at least", 4*v*v-p)


def trace(words):
    return sum((i & j).bit_count()**2 for i in words for j in words)


def regular(n):
    zero = (0,)*n
    levels = [{zero}]
    matches = [tuple(1 << i for i in p) for p in permutations(range(n))]
    for _ in range(n):
        levels.append({tuple(a+b for a, b in zip(t, m))
                       for t, m in product(levels[-1], matches)
                       if not any(a & b for a, b in zip(t, m))})
    return levels


def growth():
    # Reconstruct graphs by adding matchings. Test all disjoint ordered pairs.
    pairs = equal = 0
    for n in range(2, 6):
        levels = regular(n)
        require(len(levels[-1]) == 1)
        for j in range(1, n):
            for k in range(1, n+1-j):
                for a, b in product(levels[j], levels[k]):
                    if any(x & y for x, y in zip(a, b)):
                        continue
                    c = tuple(x+y for x, y in zip(a, b))
                    gap = trace(c)-trace(a)-4*j*j*k*k-k**4
                    require(gap >= 0)
                    pairs += 1
                    equal += (gap == 0)
    require((pairs, equal) == (98732, 0))
    print("Disjoint regular pairs", pairs, "equalities", equal)


if __name__ == "__main__":
    estimates()
    growth()

"""Endpoint checks for changing the cut and testing two shores of supplies."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Assertions required")


def bounds():
    x = Q(".45")
    assert 1-8*x**3 > Q(".108")
    assert x-2*x**4 < min(Q(".38"), Q(".108")*(3+x))
    assert 2*(1-Q(".108")) > Q("1.70")*(2*Q(".38"))
    fee, c, p = Q(".30"), Q(".006"), Q(".02")
    assert fee*p == c and 2*Q(".021")/(1+fee) < Q(1, 3)
    omega, g, rho = Q(".844"), Q("1.10"), Q(".82")
    L = 1-x-x*x
    assert L == Q(".3475") and 1-(Q(1, 3)-p)/2 < omega
    assert (1+fee)*omega < g and (g-rho)/2+omega < g
    assert 1-fee < omega and g-omega == Q(".256")
    cap = 1/(g-omega)+1/omega
    assert omega*cap < Q("4.30") and cap < Q("5.10")
    assert 4*(g-L+Q("4.66")*c) < Q("3.13") < 1/fee
    assert g*(2*p)+p/2+p/Q(".85")+Q("6.80")*c < Q(".119")
    assert 2/rho < Q("2.44")
    for j in (0, Q("2.13")):
        a = Q("5.10")+Q("2.44")*j
        err = ((Q("2.17")*rho+g)*(1+j)**2 + j*j/2 + Q("2.5")
               + (Q("1.04")*rho*(1+j)+omega)*a+rho*a*a/4)
        gap = 1+L-g+(1-rho)*j-c*err
        assert gap > Q(".085")
        print("Cut endpoint", j, "gap", gap)
    lo, hi, u = Q(3, 8), Q(2, 5), Q(".018")
    assert lo*(1-x)-u*hi**2 > x*x
    assert 5-12*hi-u*(8*hi+1-lo) > 0
    b = (1-2*lo)*(3*lo-1)-u*(5*lo**2+x*x+(1-lo)*(x+lo))
    assert 4*lo**2*b/(1-lo) > Q(".0051") > p*p
    assert 1/(Q(1, 3)-p)-3 == Q(9, 47)
    assert 4*(Q(1, 3)-p)**2 > p


def child():
    y = Q(2, 3)
    assert 3+y**4+(1-y)**4-Q(7, 8)*(3+y) == Q(1, 648)
    assert 4*y**3-4*(1-y)**3-Q(7, 8) > 0
    assert Q(".16")/3+Q(".042") < Q(1, 8)
    b, m, u = Q(".06"), Q(8, 3), Q(1, 8)
    assert m-(1+b)-u > (1+b)**2
    assert Q(".25")-4*b-b*b == Q(".0064")
    assert 2*(1-u/m)**2 > 3*b


def sorted_shores():
    """All pairs of sorted line loads on small grids, including non-grid e."""
    count = 0
    for d in range(1, 6):
        by_sum = {}
        for seq in combinations_with_replacement(range(d+1), d+1):
            by_sum.setdefault(sum(seq), []).append(seq)
        for edges, seqs in by_sum.items():
            for a, b in product(seqs, repeat=2):
                gain = sum(max(0, 10*(i+j)-13*d) for i, j in zip(a, b))
                assert 10*sum(i*i+j*j for i, j in zip(a, b)) <= 13*d*edges+d*gain
                count += 1
    print(count, "ordered pairs of sorted shores passed")


if __name__ == "__main__":
    bounds()
    child()
    sorted_shores()

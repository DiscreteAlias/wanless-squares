"""Exact endpoint and cut arithmetic for the interval from 51/100 to 3/5."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Assertions required")


def prefix():
    x = Q(".60")
    ell = x**4+(1-x)**4+2*(2*x-1)**4
    d = x-ell
    rate, cap = Q(7, 4), Q(1, 8)
    assert 1-x == 2*(2*x-1)
    assert 4*x**3-4*(1-x)**3+16*(2*x-1)**3 == Q(".736") < 1-cap
    assert d == Q(".4416") < Q(".442") and d < cap*(3+x)
    assert 1-rate*cap > cap and (1+rate)*d < Q("1.51")
    assert 2*(1-cap) >= rate > 2*rate*d
    print("Maximum parent deficit", d)


def charges():
    fee, limit = Q(".25"), Q(".004")
    p = limit/fee
    assert p == Q(".016") and 2*Q(".013")/(1+fee) < Q(".51")
    lo, hi = Q(".51")-p, Q(".60")
    L = 1-hi-hi**2
    omega, gamma, rho = Q(".753"), Q(".945"), Q(".82")
    assert L == Q(".04") and 1-lo/2 == omega
    assert min(lo*(1-lo), hi*(1-hi)) == Q(".24")
    assert (1+fee)*omega < gamma and 1-fee <= omega
    assert 2*Q(".38") <= gamma and Q(".88") < gamma
    assert gamma-omega == Q(".192")
    mult = omega*(1/(gamma-omega)+1/omega)
    assert mult < Q("4.93") and Q("2.5")+mult/2 < Q("4.97")
    group = Q("3.70")
    assert 4*(gamma-L+Q("4.97")*limit) < group < 1/fee
    interior = Q(".875")
    assert interior == (2-fee)/2
    charge = Q("1.10")*2*p+p/2+p/interior+Q("7.43")*limit
    assert charge < Q(".092") < 1+L-gamma == Q(".095") < 1-interior
    print("Positive movement error coefficient", charge)
    omega = Q(".745")
    xi = (gamma-rho)/2
    assert 1-Q(".51")/2 == omega and xi == Q(".0625")
    assert xi+omega <= gamma and (1+fee)*omega <= gamma
    assert Q(".88")+xi <= gamma and Q(".88")+Q(".02") <= gamma
    assert 2*rho-1 == Q(".8")**2 and rho-Q(".8") == Q(".02")
    S, P = Q("6.35"), Q("6.72")
    assert gamma-omega == Q(".20")
    assert 1/omega+1/(gamma-omega) < S and 1/(omega*(gamma-omega)) < P
    for j, minimum in [(Q(0), Q(".010")), (group-1, Q(".070"))]:
        error = ((Q("2.17")*rho+Q("1.10"))*(1+j)**2+j**2/2+Q("2.5")
                 + (Q("1.04")*rho*(1+j)+omega)*(S+2*j/rho)
                 + rho*(P+S*j/rho+j*j/rho**2))
        gap = 1+L-gamma+(1-rho)*j-limit*error
        assert gap > minimum
        print("Integer-side gap", j, gap)


def sorted_move():
    # All pairs of sorted shores of length d+1, entries 0,...,d.
    # Clear W and the savings inequality with the multiplier 4*d^3.
    count = 0
    for d in range(1, 6):
        by_mass = {}
        for shore in combinations_with_replacement(range(d+1), d+1):
            W = sum(x*x for x in shore)
            by_mass.setdefault(sum(shore), []).append((shore, W))
        for mass, choices in by_mass.items():
            for (f, a), (g, b) in product(choices, repeat=2):
                savings = sum(max(4*(x+y)-5*d, 0) for x, y in zip(f, g))
                assert d*savings >= 4*(a+b)-5*d*mass
                count += 1
    print("Sorted shore pairs", count)


if __name__ == "__main__":
    prefix()
    charges()
    sorted_move()

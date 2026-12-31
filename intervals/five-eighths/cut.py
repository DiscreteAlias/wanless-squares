"""Rational endpoints for the five-eighths cut. Decimal literals are exact."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")


def prefix():
    x = Q(5, 8)
    a, b = 2*x-1, 2-3*x
    assert a >= b >= a-b == 5*x-3
    ell = x**4+(1-x)**4+a**4+b**4+(a-b)**4
    assert 4*x**3-4*(1-x)**3+8*a**3-12*b**3+20*(a-b)**3 == Q(29, 32)
    assert x-ell == Q(459, 1024) < Q(".45") == Q("3.60")/8
    assert Q("1.60") > Q("2.75")*Q(".45")
    assert 2*Q(".45") < 1 and 1-Q(7, 32) > Q(1, 8)
    assert 2*Q(".005")/Q("1.25") < Q(".60")
    print("Parent deficit cap", x-ell)


def cut():
    eta, fee = Q(".0045"), Q(".25")
    gamma, rho = Q(".90"), Q(".87")
    hi = Q(5, 8)
    low = Q(3, 5)-eta/fee
    omega = Q(".71")
    assert low == Q(".582") and 1-low/2 < omega
    assert hi+hi**2-1 == Q(1, 64)
    assert 1-hi*(1-hi)/2 < Q(".883")
    assert Q(".75")-hi*(Q(".75")-hi)/2 < Q(".73")
    assert Q("1.25")*omega < gamma
    assert omega*(1/Q(".17")+1/Q(".73")) < Q("5.15")
    group = Q("3.76")
    assert 4*(gamma+Q(1, 64)+Q("5.075")*eta) < group < 1/fee
    left = 1-Q(1, 64)-gamma
    assert left == Q(".084375") < 1-Q(".875")
    cost = Q("1.60")+1/Q(".875")
    budget = max((Q("1.10")+cost)/fee, cost*group+Q("7.65"))
    assert budget < Q("18.1") and Q("18.1")*eta < left
    print("Positive movement gap at least", left-Q("18.1")*eta)

    omega = Q(".70")
    xi = (gamma-rho)/2
    assert xi == Q(".015") and 2*rho-1 == Q(".74")
    assert Q(".60")*Q(".74") > Q(".26")
    assert (rho-Q(".01"))**2 < 2*rho-1
    assert Q(".883")+max(xi, Q(".01")) < gamma
    assert omega/Q(".383")+Q("2.5") < Q("4.33")
    assert 4*(Q(".766")+Q(1, 64)+Q("4.33")*eta) < Q("3.22")
    last = 0
    for row in [("0", ".30", "6.43", "7.15", "2.76"),
                (".30", ".52", "4.31", "3.59", "2.76"),
                (".52", ".87", "3.00", "2.12", "2.22")]:
        a, b, S, P, end = map(Q, row)
        assert last == a and b > a
        last = b
        assert end+1 >= (Q("3.22") if a >= Q(".52") else group)
        m = max(gamma-omega, a+xi)
        n = gamma+a-m
        assert n >= m and 1/m+1/n <= S and 1/(m*n) <= P
        for j in (Q(0), end):
            error = ((Q("2.17")*b+Q("1.10"))*(1+j)**2+j*j/2+Q("2.5")
                     + (Q("1.04")*b*(1+j)+omega)*(S+2*j/rho)
                     + rho*(P+S*j/rho+j*j/rho**2))
            gap = left+(1-rho)*j-eta*error
            assert gap > Q(".007")
            print("Integer side", a, b, "endpoint", j, "gap", gap)
    assert last == rho


if __name__ == "__main__":
    prefix()
    cut()

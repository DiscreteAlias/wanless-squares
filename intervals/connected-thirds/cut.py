"""All scalar checks for the last two-thirds cut. Use rational arithmetic."""
from fractions import Fraction as Q
from runpy import run_path
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required")

gamma, rho, omega, fee = map(Q, (".902", ".88", ".70", ".23"))
xi = (gamma-rho)/2
grid = list(map(Q, ("5/8", ".635", ".645", ".655", ".66", "2/3")))
etas = list(map(Q, (".00465", ".0044", ".0036", ".00255", ".0021")))
mesh = list(map(Q, ("0", ".18", ".36", ".54", ".72", ".88")))


def prefix():
    lo, hi = grid[0], grid[-1]
    for x in (lo, hi):
        a, b = 2*x-1, 2-3*x
        assert 1 >= x >= 1-x >= a >= 2*b >= 0
    x = Q(51, 80)
    a, b = 2*x-1, 2-3*x
    D = x-x**4-(1-x)**4-a**4-2*b**4
    slope = 1-4*x**3+4*(1-x)**3-8*a**3+24*b**3
    assert slope == Q(1, 256) and D == Q(920023, 2048000)
    cap = Q(".45")
    assert D+slope*(hi-x) == Q(2760769, 6144000) < cap < (3+lo)/8
    assert 1+lo > Q(11, 4)*cap and 2*cap < 1 and 1-Q(7, 32) > Q(1, 8)
    assert 2*Q(".013")/(1+fee) < lo and (2+fee)/2 == Q("1.115")
    boxes = run_path(str(Path(__file__).with_name("expand.py")))
    for i, eta in enumerate(etas):
        assert boxes["DOMAINS"][f"mv{i}"] == (grid[i], grid[i+1])
        assert boxes["CASES"][f"mv{i}"] == ((eta, Q(".013")), (0,))
    print("Tangent cap", D+slope*(hi-x))


def L(v):
    return 1-v-v*v+Q(".45")*(1-v)*(2*v-1)


def repair():
    v, y = Q(3, 5), Q(2, 3)
    assert grid[0]-max(etas)/fee > v and y/(1+y) == Q(".4")
    assert Q(".55")*Q("2.58")+Q(".45")*Q("1.5") == Q("2.094")
    assert Q(".346")**2 < v*(2*v-1) < Q(".347")**2
    w0 = 1-v/2-v*v/(2*(1+v))
    assert Q(".55")*w0+Q(".45")*(3+Q(".347"))/4 < omega
    assert Q(".55")*(-1+1/(2*(1+v)**2))+Q(".45")*(4*v-1)/(8*Q(".346")) < 0
    assert Q(".35")-Q("3.8")*v < 0 and L(y) == -Q(11, 180)
    assert 3*v*v/4 > (1-v)*(2*y-1)


def caps():
    y, z = grid[-1], 1-fee
    assert (1-y*(1-y))/2 < Q(".389")
    assert z-y*(z-y)/2 < Q(".736") < Q(".74")
    assert max(2*Q(".389"), z, (1+fee)*omega, y+omega*(1-y)) < gamma
    assert gamma-Q(".74") >= Q(".16")
    assert omega*(1/Q(".16")+1/Q(".74")) < Q("5.33")
    assert omega/Q(".389") < Q("5.33")/2
    assert 4*(gamma-L(y)+Q("5.765")*max(etas)) < 4 < 1/fee
    assert max(etas)/fee < Q(".021") < Q(".033")
    assert 3*Q("1.04")**3*Q(".066") < Q(".23")
    assert 1/(1-Q(".033")/(1-2*Q(".033"))) < Q("1.04")
    assert 1/(2-Q("2.04")*Q(".033")) < Q(".54")
    # A_* at the floor and mixed caps.
    assert xi == Q(".011") and omega+xi < gamma
    assert 2*rho-1 == Q(".76") and Q(".60")*Q(".76") > Q(".24")
    assert 1-y*(1-y)/2+xi < gamma
    assert 4*Q(8, 15)*Q(".38") > (Q(".878")+Q(1, 45))**2
    assert mesh[0] == 0 and mesh[-1] == rho


def moving(gap, eta):
    inner = 1-fee/2
    assert inner == Q(".885") and 1-inner == Q(".115")
    assert max(Q("1.10")/fee, Q("1.10")+1/inner+Q("8.43")) < Q("10.67")
    assert gap > Q("10.67")*eta
    assert min(1-inner, (3*(1-inner)+gap)/4) > Q(".095")
    assert Q("2.7")+1/inner+Q("8.43")/16 < Q("4.36")
    assert Q("4.36")*eta/fee < Q(".095")


def stationary(gap, price, eta, h, H):
    m = max(Q(".20"), h+xi)
    n = gamma+h-m
    assert 0 < m <= n and gamma-omega >= Q(".20")
    S, P = 1/m+1/n, 1/(m*n)
    cap = min(gamma, 2*max(Q(".389"), gamma-h))
    end = 4*(cap-price+Q("5.765")*eta)-1
    assert end > 0 and h < H
    for j in (Q(0), end):
        cost = ((Q("2.17")*H+Q("1.10"))*(1+j)**2+j*j/2+Q("3.10")
                + (Q("1.04")*H*(1+j)+omega)*(S+2*j/rho)
                + rho*(P+S*j/rho+j*j/rho**2))
        yield gap+(1-rho)*j-eta*cost


def cut():
    count, lowest = 0, 1
    for y, eta in zip(grid[1:], etas, strict=True):
        price = L(y)
        gap = 1+price-gamma
        moving(gap, eta)
        values = [v for h, H in zip(mesh, mesh[1:])
                  for v in stationary(gap, price, eta, h, H)]
        count += len(values)
        assert min(values) > Q(".0021")
        lowest = min(lowest, *values)
        print("Upper ratio", y, "minimum integer-side margin x 10^6 floored",
              (10**6*min(values))//1)
    assert count == 50 and lowest == Q(3327791, 1575000000)


def endpoint():
    # Directly construct the endpoint examples at m=1..4 and two quotients.
    for m in range(1, 5):
        for q in (2, 4):
            d, n = 3*m, (3*q+2)*m
            first = (q-1)*d
            def hit(i, j):
                if min(i, j) < first:
                    return i//d == j//d
                a, b = (i-first)//m, (j-first)//m
                return (a < 2) != (b < 2) or a == b >= 2
            rows = [{j for j in range(n) if hit(i, j)} for i in range(n)]
            assert all(len(a) == d for a in rows)
            assert all(sum(j in a for a in rows) == d for j in range(n))
            assert sum(len(a & b)**2 for a in rows for b in rows) == (81*q+18)*m**4
    print("Eight endpoint constructions passed")


if __name__ == "__main__":
    prefix()
    repair()
    caps()
    cut()
    endpoint()

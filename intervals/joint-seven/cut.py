"""Use exact fractions for the child cut, the growth split and all late charges."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")

here = Path(__file__).resolve().parent
mark = run_path(str(here.parents[1]/"checks"/"joint_seven_tenths.py"))["mark"]
gamma, rho, omega, fee = map(Q, (".907", ".89", ".61", ".23"))
xi = (gamma-rho)/2
bands = (
    ("A", Q(2, 3), Q(9, 13), Q(".0021"), Q("-.055"), Q(".117")),
    ("B", Q(9, 13), Q(".7"), Q(".00055"), Q("-.08"), Q(".110")),
    ("C", Q(".7"), Q(5, 7), Q(".001"), Q("-.055"), Q(".170")),
)


def child():
    assert 1/Q(".665")-1 < Q(".505") and 1/Q(9, 13)-1 == Q(4, 9)
    assert Q(".016")/Q(".11") < Q(".146") < Q(4, 9)-Q(".298")
    for s in map(Q, (".298", ".505")):
        assert 1-s*(1-s)/2 < Q(".90") and 1-s/2 < Q(".86")
    for y in (Q(4, 9), Q(".505")):
        assert Q(".89")-y*(Q(".89")-y)/2 < Q(".80")
    assert 2*Q(".298") > Q(".555")
    for p in map(Q, (0, ".146")):
        w = Q(7, 9)+p/2
        cap, total = Q(".80")+p/2, Q(".90")+Q(".555")*p
        assert Q("1.11")*w <= total < 2*cap
        assert w < cap and w < 8*(total-cap)
    assert 1/Q(".9")+Q(7, 9)/(Q(".9")-Q(7, 9))+1 < 9
    grid = list(map(Q, [".665", ".67", ".675", ".68", ".685", ".69", "9/13"]))
    for i, rate in enumerate([".064", ".076", ".088", ".100", ".112", ".117"]):
        l, u = grid[i:i+2]
        y = 1/l-1
        sigma, eta = Q(rate), Q(".0021")
        assert 1-u-u*u+sigma >= Q("-.055")
        c = 2-y-y*y-Q(".90")
        for t in map(Q, (".003", ".016")):
            assert (c-13*t)*t > sigma*eta/l**4
        mark("A"+str(i+1), (l, u, sigma, eta, ".013", ".046", ".033"),
             (y, ".006", ".003", c-13*Q(".003"), ".90", ".86"))


def common():
    l, u = Q(".657"), Q(5, 7)
    assert Q(".4") <= 1/u-1 < 1/l-1 < Q(".523") < Q(2, 3)
    assert Q("2.5")+(u/(1+u))**2/2 < Q("2.59")
    assert 1-l/2-l*l/(2*(1+l)) < omega
    assert 1-Q(".665")/2-Q(".065") < omega
    # A0 and A1 increase. The dependence on v is maximal at u here.
    assert (1-u*(1-u))/2 < Q(".398")
    assert max(2*Q(".398"), (1+fee)*omega, omega) < Q(".80")
    assert Q(".19")+omega == Q(".80")
    assert omega*(1/Q(".19")+1/omega)/2 < Q("2.11")
    t = 1-fee
    assert t-u*(t-u)/2 < Q(".751") < Q(".755")
    assert max(t, (1+fee)*omega) < gamma
    assert 1-u/2-omega > 0 and 1-u*(1-u)/2 == Q(44, 49) < Q(".898")
    assert gamma-Q(".755") > Q(".15")
    assert omega*(1/Q(".15")+1/Q(".755")) < Q("4.90")
    assert xi == Q(".0085") and Q(".898")+xi < gamma
    assert 2*rho-1 == Q(".78") > u and l*Q(".78") > Q(".22")
    assert (rho-Q(".007"))**2 < Q(".78")
    assert (1+fee)*omega+2*xi < gamma


def moving(gap, eta):
    inner = 1-fee/2
    assert inner == Q(".885") and 1-inner == Q(".115")
    assert max(Q("1.10")/fee, Q("1.10")+1/inner+Q("8.50")) < Q("10.74")
    assert gap > Q("10.74")*eta
    assert min(1-inner, (3*(1-inner)+gap)/4) > Q(".089")
    assert Q("2.7")+1/inner+Q("8.50")/16 < Q("4.37")
    assert Q("4.37")*eta/fee < Q(".089")


def stationary(gap, eta):
    for h, H in [(Q(0), Q(".45")), (Q(".45"), rho)]:
        m = max(Q(".297"), h+xi)
        n = gamma+h-m
        assert 0 < m <= n and gamma-omega == Q(".297")
        S, P = 1/m+1/n, 1/(m*n)
        for j in (Q(0), Q(3)):
            cost = ((Q("2.17")*H+Q("1.10"))*(1+j)**2+j*j/2+Q("3.60")
                    + (Q("1.04")*H*(1+j)+omega)*(S+2*j/rho)
                    + rho*(P+S*j/rho+j*j/rho**2))
            yield gap+(1-rho)*j-eta*cost


def cut():
    assert 1+Q(".8")*fee == Q("1.184") and 4 < 1/fee
    for (key, l, u, eta, price, sigma), low in zip(bands, [".665", ".691", ".698"], strict=True):
        v = l-eta/fee
        assert v > Q(".657") and eta/fee < Q(".010")
        assert l-Q(".8")*eta/Q("1.184") >= Q(low)
        assert 1-u-u*u+sigma >= price
        assert Q(".8")*(v*(2*v-1)-Q(".010")**2/4) > sigma
        assert Q(".80")-price+Q("5.71")*eta < 1
        gap = 1+price-gamma
        assert gap >= Q(".013")
        moving(gap, eta)
        values = list(stationary(gap, eta))
        assert len(values) == 4 and min(values) > Q(".0042")
        print(key, "stationary margin in millionths >=", int(10**6*min(values)))


if __name__ == "__main__":
    child()
    common()
    cut()
    print("PASS six child rows, three growth splits, 12 stationary endpoints")

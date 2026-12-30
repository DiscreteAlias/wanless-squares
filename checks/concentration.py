"""Rational constants in docs/concentration.md. Decimal strings are exact."""
from fractions import Fraction as Q


def check(cond):
    if not cond:
        raise ValueError("Concentration comparison failed")


def grouping():
    S = Q(".033")
    check(1/(1-S/(1-2*S)) < Q("1.04"))
    check(1/(2-Q("2.04")*S) < Q(".54"))
    # (p+1.04s)^3-p^3 divided by s is at most .23(p+s).
    a = Q("1.04")
    check((3*a+3*a*a)*S < Q(".23") and a**3*S < Q(".23"))
    check(4*a+Q(".23") < Q("4.4"))
    check(4*a > 2+Q(".54"))
    check(1-2*S-Q(1, 3) > Q(".5"))
    check(1-Q("5.5")*S > 0 and Q(".26") > S)


def line_checks():
    for rho, lo, hi, gamma in [(Q(".82"), Q(1, 3), Q(".6"), Q(1)),
                               (Q(".8"), Q(".43"), Q(".51"), Q("1.03"))]:
        xi = (gamma-rho)/2
        t = 2*rho-1
        m = Q(".02") if rho == Q(".82") else Q(".026")
        check((rho-m)**2 <= t)
        check(t >= hi)
        for v in (lo, hi):
            check(1-v*(1-v)/2+xi <= gamma)
            check(1-v*(1-v)/2+m < gamma)
        check(xi+1-lo/2 <= gamma)
    check(Q(".6")*Q(".64") > Q(".36"))
    check(Q(".36")**2/4 < Q(".64")*(Q(".64")-Q(1, 3))/3)
    check(Q(".01")*Q(".4")/Q(".6") < Q(".007"))
    for v in map(Q, [".43", ".51"]):
        check(v*(Q(".60")-v)/2 > Q(".007"))
        check(v*(Q(".62")-v)/2 > Q(".026"))


def concentrated():
    c = Q(".001")
    check(4*(1+Q(".6")**2+Q("3.5")*c) < Q("5.5"))
    check(165*c < Q(".18"))
    check(6+1/Q(".70") < Q("7.43"))
    r = Q(".82")
    check(Q("2.17")*r+(Q("1.04")*r+Q(5, 6))*Q("7.43")
          +r*Q(60, 7)+Q("1.1") + Q(".5")+Q("2.5")+2 < 30)
    check(2-2*Q(".6")**2-330*Q(1, 5000) == Q("1.214"))
    check(1-Q(".6")-Q(".6")**2 >= Q(165, 5000))


def small_cut():
    y = Q(".43")
    check(y >= Q(3, 7))
    check(8*y**3-8*(1-y)*(1-2*y)**2-8*(1-2*y)**3 > Q(".5"))
    check(Q(49, 51) > Q(21, 22))
    e = Q(".006")
    check(e/Q(".30") == Q(".02"))
    L = 1-Q(".51")-Q(".51")**2
    check(L == Q(".2299"))
    w = 1-y/2
    g = Q("1.03")
    check(w*Q("1.30") < g)
    check(g-w == Q(".245"))
    check(w*(1/(g-w)+1/w) < Q("4.21"))
    check(4*(g-L+Q("4.61")*e) <= Q("3.32"))
    S = Q(".0201")
    check(e/Q(".3") < S and Q("3.32")*e < S)
    check(Q("1.1")*(Q(".02")+S)+S/2+S/Q(".85")+Q("6.71")*e < Q(".13"))
    t, u = g-w, 1-Q(".51")/2
    check(1/t+1/u < Q("5.43") and 1/(t*u) < Q("5.48"))
    check(Q("5.43")/Q(".8") < Q("6.79") and 1/Q(".8")**2 < Q("1.563"))
    for j in (Q(0), Q("2.32")):
        error = ((Q("2.17")*Q(".8")+Q("1.1"))*(1+j)**2+j*j/2+Q("2.5")
                 +(Q(".832")*(1+j)+w)*(Q("5.43")+Q("2.5")*j)
                 +Q(".8")*(Q("5.48")+Q("6.79")*j+Q("1.563")*j*j))
        gap = 1+L-g+Q(".2")*j-e*error
        check(gap > Q(".06"))
        print("Integer cut endpoint", j, "margin", gap)


if __name__ == "__main__":
    grouping()
    line_checks()
    concentrated()
    small_cut()
    print("Supplier and small-cut constants passed.")

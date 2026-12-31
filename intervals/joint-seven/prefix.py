"""Exact interval and prefix arithmetic for the three parent cuts."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")


def score(x, last=False):
    t = 3*x-2
    return x**4+2*(1-x)**4+2*t**4+((5-7*x)**4 if last else t**4)


def derivative(x, last=False):
    t = 3*x-2
    return 4*x**3-8*(1-x)**3+24*t**3+(-28*(5-7*x)**3 if last else 12*t**3)


def prior():
    # 1.70 is valid throughout this box. The maximum may be the last hole.
    l, u = Q(".689"), Q(9, 13)
    a, b = Q(".04"), Q(".07")
    assert b <= Q(".108") and 2*b < Q(".205")
    assert score(l)-Q("1.70")*b*Q(".45") > (u-Q(".32"))**2
    assert Q(".205")-b > Q(".02") and Q(".32")+u-l < Q(".33")
    assert 0 < score(u)-score(l) < Q(".55")*a*(Q(".205")-a)
    print("Padding slack in millionths >=", int(10**6*(Q(".55")*a*(Q(".205")-a)-score(u)+score(l))))


def main():
    prior()
    lo, first, second, hi = Q(2, 3), Q(9, 13), Q(".7"), Q(5, 7)
    x = Q(".68")
    assert 0 < derivative(lo) < derivative(x) < 1
    assert x-score(x)+(1-derivative(x))*(first-x) < Q(".45")
    assert derivative(first) > 1 and first-score(first) < Q(".445")
    assert derivative(second, True) > 1 and second-score(second, True) == Q(".4434")
    assert score(second) == score(second, True)
    for i, (l, u, D, bound, e) in enumerate([
        (lo, first, ".45", ".125", ".27"),
        (first, second, ".445", ".125", ".33"),
        (second, hi, ".4434", ".12", ".26"),
    ]):
        last = i == 2
        D, bound, e = map(Q, (D, bound, e))
        assert D/(3+l) < bound <= Q(1, 8)
        assert 1+l > Q("2.75")*D and 2*D < 1
        for z in (l, u):
            s, t = 1-z, 3*z-2
            assert z >= 2*s and (s >= 3*t >= 0 if not last else 3*t >= s >= 2*t >= 0)
        # The difference increases in deficiency. At e it increases in x
        # since the second derivative of score is at least 12*l*l.
        assert 2*(l-D) > Q(7, 32)
        assert 12*l*l > 2 and derivative(l, last) > 2*(l-e)
        assert score(l, last)-Q(7, 32)*e > (l-e)**2
    for e, slope in ((".02", ".042"), (".046", ".1"),
                     (".0007", ".00145"), (".0015", ".0031")):
        assert Q("1.75")*Q(e) < Q(slope)
    assert Q(".02")+Q(".024") < Q(".046")
    assert 2*Q(".013")/Q("1.23") < lo
    assert 2*Q(".125")/Q("1.11") < Q(4, 9)
    print("PASS prefix, square costs and movement ranges")


if __name__ == "__main__":
    main()

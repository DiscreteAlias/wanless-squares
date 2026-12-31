"""Rational checks for the partial Gram and marking argument."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")


def shared():
    l, u = Q(".665"), Q(5, 7)
    assert l*l-(u+Q(".26"))**2/4 > Q(".17")
    assert l*l-Q(".13") > Q(".17")
    assert l*l+1-u-Q(".26") > Q(".17")
    assert l*l/(2*(1+l)) >= Q(".13")
    assert u*u/(2*(1+u)) <= Q(".15")
    assert (u/(1+u))**2/2 < Q(".09")
    v = Q(".7")
    omega = 1-v/2-v*v/(2*(1+v))
    assert 2-v-v-v*v-omega*(1-v) == Q(-71, 1700)
    # omega_1 = 1-v/2+(2v-1+sqrt(v(2v-1)))/4
    base = 2-2*v-v*v+(1-v)*(2*v-1)-(1-v)*(1-v/2+(2*v-1)/4)
    assert base == Q(1, 200) and (1-v)**2*v*(2*v-1)/16 == 7*Q(3, 200)**2
    assert 2-2*v-v*v+Q(".17")-(1-v)*(1-v/2-Q(".065")) == Q(".1045")


def mark(label, bounds, data):
    l, u, sigma, eta, tau, L0, L1 = map(Q, bounds)
    y, limit, T, mu, M, w = map(Q, data)
    assert Q(".665") <= l <= u <= Q(5, 7) and 0 < sigma <= Q(".17")
    assert 1/l-1 <= y and 4*sigma*eta/l**4 < limit
    assert 0 < w <= M and mu*l*l > sigma
    assert 2*tau <= L1 <= L0 and L1**2 >= eta/2 and L0**2 >= eta
    a = eta/tau
    assert a < l and l*(l-a)-Q(".30")*a-2*u*L0 >= sigma
    assert l*(2*l-1)-2*u*L0-4*eta >= sigma
    psi = 2*M-(2-y-y*y)+6*T+2*(1+w)*L1/l
    kink = (mu+psi)/M
    assert 0 < kink < 2
    margins = [l*l*max(mu, M*z-psi)-sigma*z-2*u*L1*(2-z) for z in (0, kink, 2)]
    assert min(margins) > 0
    print(label, "marking margin in millionths >=", int(10**6*min(margins)))


def main():
    shared()
    assert 1/Q(".7")-1 == Q(3, 7) and 1/Q(".691")-1 <= Q(".4472")
    assert 1/Q(5, 7)-1 == Q(2, 5) and 1/Q(".698")-1 <= Q(".433")
    for s in map(Q, (".34", ".4472")):
        assert 1-s*(1-s)/2 <= Q(".89") and 1-s/2 <= Q(".83")
    for t in map(Q, (".001", ".0045")):
        assert (Q(".452")-25*t)*t > Q(".0011")/4
    for t in map(Q, (".0018", ".031")):
        assert (Q(".439")-13*t)*t > Q(".0029")/4
    assert Q(".489")-19*Q(".0018") >= Q(".454")
    mark("B", ".691 .7 .110 .00055 .010 .024 .020".split(),
         ".4472 .0011 .001 .427 .89 .83".split())
    mark("C", ".698 5/7 .170 .001 .010 .032 .023".split(),
         ".433 .0029 .0018 .454 .89 .83".split())
    print("PASS joint repair at 7/10, mixed margin 209/2000")


if __name__ == "__main__":
    main()

"""Rational checks for the large interval, conditional on the orbit and repair lemmas.

Run with Python 3.10+ and assertions enabled. Decimal literals are exact.
The checks allow a normalized shortfall of 10^(-9) wherever stated.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def values(s):
    return tuple(map(Q, s.split()))


def b(x):
    return x**4 + 2*(1-x)**4 + 3*(3*x-2)**4


def db(x):
    return 4*x**3 - 8*(1-x)**3 + 36*(3*x-2)**3


def P(e):
    return 2*e**2 + 8*e**3/3


def f(u):
    return 2*u*(1+u)


X, Y = Q(9, 13), Q(7, 10)
C, eps, eta, pen, p, h = values(".445 1e-9 .00055 .18 .001 .0012")
v, top = values(".691 .4472")

# Euclidean lower bound. b'' is a sum of nonnegative terms.
assert Q(1)/Y - 1 == Q(3, 7) and Q(1)/X - 1 == Q(4, 9)
assert db(X) > 1 and X-b(X)+eps < C
assert not any(X <= Q(r, d) <= Y for d in range(1, 10) for r in range(d))
assert 10*v > 6  # integral vd is at least seven

# First q-2 deletions, including an empty prefix when q=2.
z = Q(1, 8)
assert C/(3+X) < z < 1-f(z)
assert 2*(1-z) - f(z) > Q("1.45")
assert 1+2*(1+z) == Q("3.25") and 1-Q("3.25")*z > 0
# Z <= (C-e)/(2+X-3.25e), decreasing on [0,C].
assert 2+X > Q("3.25")*C and C < X
assert (C-Q(".33"))/(2+X-Q("3.25")*Q(".33")) < Q(".08")
assert f(Q(".08")) == Q(".1728")
for e in (Q(".33"), C):  # concavity and x-e >= 0
    assert b(X)-eps-f(Q(".08"))*e > (Y-e)**2

# Prefix estimate P. On increases the residual is 2/3 times the cubed increment.
last, decreases = values(".046 .05")
assert f(z)*last < Q("1.45")*decreases
assert 4*(last+decreases)+8*(last+decreases)**2 < 2*(1-z)
for t, rate in zip(values(".02 .046 .0007"), values(".042 .1 .00145")):
    assert P(t) < rate*t  # P(t)/t increases on t>0
assert Q(".02")+Q(".024") == Q(".044") < last
assert Q(".024") < z
assert 2*(1+z) == Q("2.25")
assert h*(1-h) > 2*eta and h < Q(".25")
assert (1-h+pen)*p > 2*eta
assert h+Q(1, 10) < Q(".25") and X-p > v
assert Q(1)/v-1 < top < Q(".5")
print("Prefix and cut checks passed")

# Growth from the whole v-square. No division by p is needed when p=0.
E = Q(".022")*Y**2
assert p < 1-Y and v*(1-Y)-E > p+E/(1-Y)
for a, end in [(v, Q(".694")), (Q(".694"), Y)]:
    E = Q(".022")*end**2
    assert min(a*(2*a-1)-E, 1-E/(1-end)) > 0
    gain = (a*(2*a-1)-E)*(1-E/(1-end))-(4*end+p)*E-2*Y**2*E/(1-end)
    assert gain > pen and 4*pen == Q(".72")
    print("Growth per 4p on", (str(a), str(end)), "at least", gain)

# Preliminary comparison and conditions for grouping.
W, cap, loss = values(".655 .4 .089")
assert 1-Y-Y**2+Q(".101") == -loss
assert 1-v/2 <= W
assert (1-Y*(1-Y))/2 <= cap  # A0(1) increases in v for v>1/2
upper = max(2*cap, cap+W, (1+pen)*W)
assert upper == Q("1.055")
ext = Q("3.5")
assert Q(2)+Q(".5")+1 == ext
assert 4*(loss+upper+(ext+W/cap)*eta) < Q("4.6")
S, zeta = values(".00271 1.01")
assert 1-Q("4.6")*pen > 0 and eta-pen*p >= 0
assert p+Q("4.6")*(eta-pen*p)+eps < S
assert Q("5.5")*S < 1 and Q(".13")*2-S > 0
assert 1-S-Q(1, 10) > Q(".5") and 1-2*S-Q(1, 10) > Q(".5")
assert 1/(1-2*S) < zeta
assert 2*zeta**2 < Q("2.1")
print("Bound on S including shortfall", p+Q("4.6")*(eta-pen*p)+eps)

# Diagonal error after completing the imbalance square.
assert 1/(2-(1+zeta)*S) < Q(".54")
assert (2+Q(".54"))/4 == Q(".635") and zeta < 2*Q(".635")
# Bound [(p+zeta*S)^3-p^3]/4 by .09*p*S+.015*S^2.
assert (3*p*zeta+3*S*zeta**2)/4 < Q(".09")
assert S*zeta**3/4 < Q(".015")
assert pen-p*p/4-Q("1.09")*S > Q(".175")
quad = Q(".65")+Q(".5")+ext
assert quad == Q("4.65")

rho, gamma, floor = values(".933 .899 .002")
shift = 2*rho-1
assert shift == Q(".866") > Y > v > Q(".5")


def envelope(t):
    # v(t-v)_+ decreases with v>=.691 for 0<=t<=1.
    a1 = t-Y*max(0,t-Y)/2
    return a1 + (max(0,t-shift)*(1-t)/(2*t) if t else Q(0))


# For t>=shift the shift is smaller than the smallest discount t-A1(t).
assert (1-shift)**2/(2*shift) < Y*(shift-Y)/2
for t in (Q(0), Y, shift):
    assert envelope(t)+W*(1-t) < gamma  # linear between consecutive knots
# On the shifted interval the envelope is k + m*t - n/t, hence increasing.
k, m, n = rho+Y**2/2, (1-Y)/2, rho-Q(".5")
assert m > 0 and n > 0 and envelope(1)+floor == Q(".897") < gamma
assert (k+W, W-m, n) == values("1.833 .505 .433")
assert (k+W-gamma)**2 < 4*(W-m)*n
assert max((1+pen)*W, W+floor, 2*floor) < gamma < rho
print("Mixed and individual caps passed")

# Positive p. Cap sum can be raised to gamma within [lo,hi].
lo, hi = values(".119 .78")
assert lo+hi == gamma and W < hi
assert 1-pen < gamma and envelope(1-pen) == Q(".778") < hi
M1 = quad + W*(1/lo+1/hi) + 1/rho
assert M1 < 19

# Zero p. r,r' >= gamma-W and r+r' >= gamma.
# Decrease the sum to gamma, then take the two endpoints by convexity.
r = gamma-W
assert 0 < r < W < gamma < rho
assert 1/r+1/W < Q("5.7") and 1/(r*W) < Q("6.3")
# c <= min(r,r') gives c*(1/r+1/r') <= 2.
M0 = quad+Q("5.7")*W+Q("2.1")*gamma+2*zeta+Q("6.3")*rho
assert M0 < 19
print("Quadratic multipliers for p>0 and p=0 at most", M1, M0)

# S_actual^2=e^2+(S_actual+e)*I, S_actual<=S and e<=eta.
assert 1-loss-gamma == Q(".012") and 1-rho == Q(".067")
e_floor = 1-loss-gamma-19*eta
i_floor = 1-rho-19*(S+eta)
assert e_floor == Q(".00155") > Q(".001")
assert i_floor == Q(".00506") > Q(".005")
print("Remaining coefficients of e and I at least", e_floor, i_floor)
print("PASS")

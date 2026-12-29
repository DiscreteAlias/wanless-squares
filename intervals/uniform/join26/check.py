"""Exact scalar checks on [4/9,197/400]. The four orbit tests are separate inputs."""

from fractions import Fraction as Q


if not __debug__:
    raise RuntimeError("Run without -O")


def values(s):
    return tuple(map(Q, s.split()))


def g(x):
    return 2*x**4 + 3*(1-2*x)**4


left, right, eps, C = values("4/9 197/400 1e-9 .375")
assert 0 < 1/right-2 < 1/left-2 <= Q(1, 3)
assert 1-8*right**3 > 0  # lower bound on derivative of a-g(a)
assert right-g(right)+eps < C < left

# Largest removed hole, deficit and the spectral fallback.
Z, e0 = values(".08 .33")
assert 8*C < 3+left and 1-2*Q(1, 8)*Q(9, 8) > C/(3+left)
assert 2*Q(7, 8)-2*Q(1, 8)*Q(9, 8) > Q("1.45")
assert 2*Q(9, 8) == Q("2.25")
assert Q("3.25")*C < 2+left
assert (C-e0)/(2+left-Q("3.25")*e0) < Z
assert 2*Z*(1+Z) == Q(".1728")
assert 8*left**3-24*(1-2*left)**3 > 2*(right-e0)
margin = min(g(left)-eps-2*Z*(1+Z)*s-(left-s)**2 for s in (e0,C))
assert margin > Q(".00837")
print("Spectral margin >=", margin)

# P23 prefix and penalties. The extra deletion is allowed in the same prefix.
assert Q(".046")*2*Q(1, 8)*Q(9, 8) < Q("1.45")*Q(".05")
assert 4*Q(".096")+8*Q(".096")**2 < Q("1.75")
assert Q(".02")+Q(".024") < Q(".046")
for t, slope in (values(".02 .042"), values(".046 .1"), values(".005 .011")):
    assert 2*t+Q(8, 3)*t*t < slope

# h, p, v and the growth estimate from a full v-component.
eta, tau, h, p, lo, kappa = values(".001 .32 .0021 .0016 .442 .0016")
assert all(not left <= Q(j,d) <= right for d in range(1,9) for j in range(d+1))
assert h*(1-h) > 2*eta and h+Q(1,9) < Q(1,4)
assert (1-h+tau)*p > 2*eta and left-p > lo
assert 0 < 1/right-2 <= 1/lo-2 <= Q(1,3) and p < 1-right
growth = lo**2*(1-2*right)*(3*lo-1)/(1-lo)
assert growth > kappa
print("Growth per unit p in quarter-trace >=", growth)

# First pairing and grouping. The following use e <= eta, S <= Smax.
W, C0, K1, Smax = values(".78 2.5 5.26 .005261")
L = 1-right-right**2
assert W >= 1-lo/2 and W >= Q(1,2)
assert 4*(2*W-L+(C0+1)*eta) < K1
assert K1*tau > 1 and K1*eta+eps < Smax
assert Smax < Q(".006") < Q(".033") and p < Q(".0021")
assert Q("5.5")*Smax+eta < 1 and Q(".13")*2-Smax > 0
assert 1-2*Smax-Q(1,9) > Q(1,2)

# P23 diagonal error and p=0 offsets. Bound the p^2 S and p S^2 terms
# by multiples of p S and the S^3 term by a multiple of S^2.
z0 = Q("1.02")
assert Q("1.01") < 1/(1-2*Smax) < Q("1.011") < z0
assert 2*z0**2 < Q("2.1")
assert 1/(2-(1+z0)*Smax) < Q(".54")
diag = (2+Q(".54"))/4
assert diag == Q(".635") and z0 <= 2*diag
assert 1+3*z0*(p+z0*Smax)/4 < Q("1.09")
assert diag+z0**3*Smax/4 < Q(".65")

# The shift vanishes below z=2*rho-1. Above it, compare a uniform upper
# bound on the shift with a uniform lower bound on v(z-v)/2.
gamma, rho, xi, M = values("1.205 .875 .18 .78")
z = 2*rho-1
assert right < z < 1
assert (1-rho)*(1-z)/z < lo*(z-right)/2
assert W <= 1 and 1+xi < gamma
assert max(W*(1+tau), W+xi, 2*xi) <= gamma
assert max(1-tau, W, xi) <= M < gamma < 2*M
cmax = gamma-2*xi
r = gamma-W
assert 0 < cmax < rho and 0 < r < rho

# Quadratic costs including the .65 S^2, .5 I^2 and C0 e^2 terms.
# In the fixed case c <= min(r1,r2), so the offset term costs at most 2*z0.
base = Q(".65")+Q(".5")+C0
moving = base+W*(1/(gamma-M)+1/M)+1/rho
fixed = base+2*W/r+Q("2.1")*cmax+2*z0+rho/r**2
J0 = 17
assert max(moving,fixed) < 16 < J0
print("Quadratic multipliers for p>0 and p=0 <=", moving, fixed)

# Split S^2=e^2+(S+e)I. Charge 1.09pS to e and I.
cost = Q("1.09")*p
cp = kappa-p**2/4
ce = 1+L-gamma-cost-J0*eta
ci = 1-rho-cost-J0*(Smax+eta)
assert cp > Q(".00159") and ce > Q(".041") and ci > Q(".0168")
assert min(ce,ci) > Q(".013") and eps/4 == Q("2.5e-10")
print("Lower coefficients of p, e and I >=", cp, ce, ci)
print("PASS")

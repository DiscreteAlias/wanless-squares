"""Rational checks of constants in the two-thirds and three-eighths arguments."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def numbers(s):
    return map(Q, s.split())


def f(z):
    return 2*z*(1+z)


def prefix(e):
    return e*e*(2+8*e/3)


eps = Q('1e-9')
a = Q(3, 8)
g = Q(45, 1024)
assert a**4*Q(20, 9) == g
assert (4096*2+180-19*8*15)//4 == 1523
for x,C,z in [(a,Q('.332'),Q('.1')), (Q(2,3),Q(4,9),Q('.122'))]:
    assert C/(3+x) < z < Q(1,8)
    assert 1-f(Q(1,8)) > C/(3+x)
    assert 2*(1-Q(1,8))-f(Q(1,8)) > Q('1.45')
    assert 2+x > (3+2*z)*C
    assert f(z) <= Q('2.25')*z
assert a-g+eps < Q('.332')
assert Q(4,9) < Q('.445') and f(Q('.122')) < Q('.295')
assert Q('.095') < Q('.18')
assert f(Q(1,8))*Q('.06') < Q('1.45')*Q('.05')
assert 4*Q('.11')+8*Q('.11')**2 < Q('1.75')
for e,k in [('.03','.063'),('.007','.015'),('.012','.025'),('.06','.13')]:
    assert prefix(Q(e)) <= Q(k)*Q(e)
print("PASS prefix bounds and terminal slopes")

eta,tau,h,p,v = numbers('.00585 .62 .012 .0075 .3675')
assert h*(1-h) > 2*eta and h+Q(1,8) < Q(1,4)
assert p*(1+tau-h)>2*eta and a-p==v
assert a**4+g > Q(7,8)*(1+a)*a**3
assert Q('.04')+a**3/2-Q(21,8)*v**2 < 0
assert p/a**2+Q(1,8) < Q('.18')
assert f(Q(1,8)) < Q('.295') and Q('.295')*a**2 > Q('.04')
print("PASS fixed-side growth and movement")

W,L,rho,gamma,xi,S = numbers('.817 .484375 .78 1.325 .275 .0205')
assert 1-v/2<=W and 1-a-a*a==L
assert v*(1-v)>Q('.2') and a<Q(1,2)
assert max(Q('.8'),Q('.4')+W,(1+tau)*W) <= gamma
assert 4*(gamma-L+(Q('2.5')+W/Q('.4'))*eta) < Q('3.47')
assert Q('3.47')*tau > 1 and Q('3.47')*eta+eps < S
assert max(p,S)<Q('.033') and Q('5.5')*S<1 and Q('.13')*2>S
assert 1/(1-S/(1-2*S)) < Q('1.04') and 2*Q('1.04')**2 < Q('2.17')
assert gamma-2*xi == Q('.775') < rho and max(W+xi,1+xi)<gamma
assert (rho-v*(2*rho-1-a)/2)**2 < 2*rho-1
r = gamma-W
assert r == Q('.508') and r<rho and 1-tau<W and gamma<2*W
assert W*(1/r+1/W)<Q('3.22') and 1/rho<Q('6.8')
assert 2*W/r < Q('3.22')
assert Q('2.17')*(gamma-2*xi)+2*Q('1.04')+rho/r**2 < Q('6.8')
assert Q('.01')-p*p/4 > Q('.009')
assert 1+L-gamma-Q('1.1')*p > Q('.15')
assert 1-rho-Q('1.1')*p > Q('.211')
print("PASS grouping, charge caps and product costs")


def margin(e,s):
    i = s-e
    return (Q('.15')*e+Q('.211')*i - Q('7.9')*s*s - Q('3.22')*e*s
            - i*i/2-Q('2.5')*e*e-Q('.003')*s)


# Separate concavity, with the upper boundary e=min(eta,s) split at eta.
for e,s in [(Q(0),Q(0)),(Q(0),S),(eta,eta),(eta,S)]:
    assert margin(e,s) >= 0
    print("PASS final margin",e,s,margin(e,s))
assert margin(eta,S)==Q('.000008149')

"""Check the same-grid comparison and outer assembly with exact fractions."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def nums(s):
    return map(Q,s.split())


def lower(a):
    return 2*a**4+(1-2*a)**4+(3*a-1)**4+min(3*a-1,2-5*a)**4


s = Q(3,8)
g = Q(45,1024)
lo, hi, radius = nums('.37495 .37505 .00005')
assert lo==s-radius and hi==s+radius and lower(s)==g
assert lo>Q(1,3) and hi<Q(2,5)
l,r = nums('.34375 .28125')
b = 8*s**3-8*(1-2*s)**3+12*(3*s-1)**3
assert b+12*(3*s-1)**3==l and b-20*(2-5*s)**3==r
assert all(not (lo<=Q(k,d)<=hi) for d in range(1,8) for k in range(d))
C,z,eta = nums('.332 .1 .00585')
assert hi-g+l*radius+Q('1e-9')<C
assert C/(3+lo)<z<Q(1,8) and 1-2*z*(1+z)>C/(3+lo)
assert 2+lo>(3+2*z)*C and 2*(1+z)==Q('2.2')
p,h,tau,v = nums('.0075 .012 .62 .36745')
assert h*(1-h)>2*eta and h+Q(1,8)<Q('.25')
assert p*(1+tau-h)>2*eta and v==lo-p
print("PASS lower model, denominator, localization and moves")

# Lower threshold for the first unit, evaluated at the worst endpoint.
assert l*radius+Q('.01')*p<Q('.000093')
assert hi**4+g-Q('.000093')>Q(7,8)*(1+hi)*hi**3
assert hi**3/2<Q(21,8)*v**2
assert 1/s-1/hi+(p+radius)/s**2+Q(1,8)<Q('.18')
assert Q(20,9)*s**4==g and Q('.295')*s*s>Q('.04')
assert Q(80,9)*hi**3<Q('.47')
assert max(l-Q('.04'),Q('.47')-r)<Q('.304')
u0 = Q('.004')
for u in (u0,Q(1,8)):
    assert s*s*v*v*(Q('.295')-2*u*(1+u))*u>Q('.304')*radius
E = u0*hi**2
assert v*(1-hi)-E>hi**2
base = v**2*(1-2*hi)*(3*v-1)-6*hi**2*E
assert base>0 and base/(1-v)-(2*hi+p)*E>Q('.0025')
print("PASS fixed-side transfer, concavity and integral enlargement")

L,W,rho,gamma,xi,S = nums('.48428 .817 .78 1.325 .275 .0205')
assert 1-hi-hi**2>=L and 1-v/2<=W
assert v*(1-v)>Q('.2') and hi<Q('.5')
assert 4*(gamma-L+(Q('2.5')+W/Q('.4'))*eta)<Q('3.47')
assert Q('3.47')*tau>1 and Q('3.47')*eta+Q('1e-9')<S
assert (rho-v*(2*rho-1-hi)/2)**2 < 2*rho-1
assert max(W+xi,1+xi,(1+tau)*W)<gamma
assert Q('.0025')-p**2/4>Q('.002')
assert 1+L-gamma-Q('1.10')*p>Q('.15')
assert 1-rho-Q('1.10')*p>Q('.211')
print("PASS uniform assembly constants")


def gap(e,s):
    i = s-e
    return (Q('.15')*e+Q('.211')*i-Q('7.9')*s*s-Q('3.22')*e*s
            -i*i/2-Q('2.5')*e*e-Q('.003')*s)


assert all(gap(e,t)>=0 for e,t in [(0,0),(0,S),(eta,eta),(eta,S)])
assert gap(eta,S)==Q(8149,10**9)
print("PASS uniform final margin", gap(eta,S))

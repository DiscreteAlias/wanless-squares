"""Additional exact checks for the D25 audit, the transfer to side 4+w and the optional upper range."""
from fractions import Fraction as Q
from math import gcd
if not __debug__:raise RuntimeError("Enable assertions")
def numbers(s): return list(map(Q,s.split()))
a,b=Q(3,7),Q(4,9)
# Audit fixed and nearby D25 proof
lo,hi,W,lam,gamma,rho,S,K,p,e,h,v,V=numbers('3/7 3000007/7000000 .724 .85 1.35 .9 .00427 4.27 .0011 .001 .0021 .427 .429')
g0=2*lo**4+3*(1-2*hi)**4
x0=Q('.6999999')
assert 1/x0-1 <=hi and 1/Q('.7')-1==lo
assert hi-g0<Q('.36') and Q('.7')-x0**4*(1+g0)+Q('1e-9')<Q('.443401')
assert Q('.0011')/Q('1.1788')<Q('.00094')<x0-Q('.699')
assert h*(1-h)>2*e and (1-h+lam)*p>2*e and lo-p>v
assert 1/(lo-p)-2<Q('.34') and hi<V
E=Q('.018')*V**2
assert v*(1-hi)-E>hi**2
old=(v*v*(1-2*V)*(3*v-1)-6*V**2*E)/(1-v)-(2*V+p)*E
assert old>Q('.0034')
L=1-hi-hi**2
assert W>1-v/2-v**2/(2*(1+v)) and 4*(2*W-L+Q('3.5')*e)<K and K*lam>1
assert W*(1+lam)<gamma
r=gamma-W
assert gamma-Q('.46')<=rho
assert Q('3.65')+2*W/r+Q('2.1')*(gamma-Q('.46'))+Q('2.02')+rho/r**2<13
coeff=[Q('.0034')-p*p/4-Q('1.09')*p,1+L-gamma-Q('1.09')*K*p-13*e,1-rho-13*(S+e)]
assert all(z>t for z,t in zip(coeff,numbers('.002 .019 .03'),strict=True))
print('Old lower bounds for growth, p, e and I',old,*coeff)
# Transfer correction and arithmetic checks
def euclid(n,d):
    t=0
    while d:
        k,r=divmod(n,d)
        t+=k*d**4
        n,d=d,r
    return t
cnt=0
for m in range(1,257):
 for j in range(0,m+1):
    if gcd(m,j)!=1: continue
    A,B=7*m+2*j,10*m+3*j
    x=Q(A,B)
    y=1/x-1; z=1/y-2; w=1/z-3
    assert Q(9,13)<=x<=Q(7,10) and a<=y<=b and Q(1,4)<=z<=Q(1,3) and w==Q(j,m)
    assert (x>=Q(23,33))==(w<=Q(1,3))
    assert gcd(A,B)==1 and 3*A-2*B==m and 7*B-10*A==j
    assert euclid(2*B+A,B)==2*B**4+A**4+2*(3*m+j)**4-m**4+euclid(4*m+j,m)
    cnt+=1
print('Three-step transfer on reduced child grids through denominator 256',cnt)
# Optional extension under stronger batch lemma
hi=Q(1,2); p=Q('.0012'); lam=Q('.68')
assert 1/(lo-p)-2<Q('.34') and (1-h+lam)*p>2*e
assert all(165*Q(1,2401)-Q('.1728')*t>(lo-t)**2 for t in numbers('.33 .375'))
assert 8*lo**3-24*(1-2*lo)**3>2*(hi-Q('.33'))
assert lo+p<b
assert 2*lo**2*(3*lo-1)/(1-lo)>Q('.18')
K,S,gamma,W,rho,L=numbers('4.81 .00481 1.22 .724 .9 .25')
assert gamma-W==Q('.496') and W*(1+lam)<gamma and 1+Q('.2')<gamma
assert 4*(2*W-L+Q('3.5')*e)<K and K*lam>1
assert Q('1.01')*(1-2*S)>1
r=gamma-W
assert Q('3.65')+2*W/r+Q('2.1')*(gamma-Q('.4'))+Q('2.02')+rho/r**2<14
assert 1+L-gamma-14*e-Q('1.09')*p>Q('.014')
assert 1-rho-14*(S+e)-Q('1.09')*p>Q('.017')
print('Optional small interval to 1/2, analytic constants only, PASS')

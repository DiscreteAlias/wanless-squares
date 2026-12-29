"""Arithmetic and Euclidean-algorithm checks for the short continuation. Python 3.11+."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Enable assertions")
x0,x1=Q('.6999999'),Q(7,10)
y0,y1=Q(3,7),Q(3,7)+Q('1e-6')
assert y0==1/x1-1 and 1/x0-1<=y1
z0,z1=(1/y1-2,1/y0-2)
assert 0<z0<=z1==Q(1,3)
assert 1/z0-3<=Q(1,3)
assert (7-10*x0)==Q('1e-6')
for lo,hi,d in [(x0,x1,10),(y0,y1,7)]:
    assert all(not(lo<=Q(i,j)<=hi) for j in range(1,d) for i in range(1,j))
def prefix(lo,hi,lower,upper):
    C=hi-lower
    assert 8*C<3+lo and C<upper<lo
    e=Q('.33')
    assert (C-e)/(2+lo-Q('3.25')*e)<Q('.08')
    assert all(lower-Q('.1728')*s>(hi-s)**2 for s in (e,upper))
    print('Score floor and cost ceiling',float(lower),float(C))
g=2*y0**4+3*(1-2*y1)**4
b=x0**4*(1+g)-Q('1e-9')
assert b>Q('.256599')
prefix(x0,x1,b,Q('.45'))
prefix(y0,y1,g,Q('.36'))
assert x0-Q('.0011')/(1-Q('.0012')+Q('.18'))>Q('.699')
L,H=Q('.427'),Q('.429')
p=Q('.0011')
assert L<y0-p<y1<H and 1/(y0-p)-2<Q('.34')
E=Q('.018')*H**2
assert L*(1-H)-E>H**2
a=(L*L*(1-2*H)*(3*L-1)-6*H**2*E)/(1-L)-(2*H+p)*E
assert a>Q('.0034')
ell=1-y1-y1**2
assert 4*(2*Q('.724')-ell+Q('.0035'))<Q('4.27')
assert 1+ell-Q('1.35')-Q('1.09')*Q('4.27')*p-Q('.013')>Q('.019')
print('Growth floor',float(a))
def euclid(n,d):
    r=0
    while d:
        j,u=divmod(n,d)
        r+=j*d**4
        n,d=d,u
    return r
for a,b in [(a,b) for b in range(1,61) for a in range(1,b+1)]:
    # w=a/(100000 b), including nonreciprocals. Compute a full child and parent trace.
    k=100000*b
    h=7*k+2*a
    d=10*k+3*a
    r=k*3+a
    assert x0<=Q(h,d)<x1
    assert (d-h,h-2*r,r-3*k,7*d-10*h)==(r,k,a,a)
    for q in (2,7,91):
        assert euclid(q*d+h,d)==q*d**4+h**4+2*r**4+3*k**4-a**4+euclid(k+a,a)
print('PASS 5490 arithmetic cases')

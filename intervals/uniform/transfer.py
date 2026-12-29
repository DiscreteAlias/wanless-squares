"""Checks for the finite-transfer formulas and small near-optimality estimates."""
from fractions import Fraction as Q
from math import gcd
if not __debug__:raise RuntimeError("Run without -O")
def args(s):return [Q(x) for x in s.split()]
def euclid(n,d):
    # Direct complete-block and complement construction, ordinary trace.
    a=0
    while d:
        if n>=2*d:
            q=(n-d)//d
            a+=q*d**4
            n-=q*d
        else:
            a+=d**4-(n-d)**4
            d=n-d
    return a
def squares(n,d,score):
    k=score-n*d*(2*d-1)
    assert k>=0 and k%4==0
    return k//4
lo,hi,a,b,c,eps,alpha,p,e,S=args('3/7 4/9 9/13 7/10 .366 1e-9 1.09 .0012 .001 .004881')
g=lambda x:2*x**4+3*(1-2*x)**4
assert hi-g(hi)+eps<c and 8*c<3+lo and 8*hi**3<1
assert (c-Q('.33'))/(2+lo-Q('3.25')*Q('.33'))<Q('.08')
assert all(g(lo)-eps-Q('.1728')*t>(lo-t)**2 for t in (Q('.33'),c))
assert 8*lo**3-24*(1-2*lo)**3>2*(hi-Q('.33'))
assert Q('4.88')*e+eps<S<Q('.006') and 1/(1-2*S)<Q('1.01')
coefs=[Q('.0034')-p*p/4-alpha*(p+eps),
       2-hi-hi**2-Q('1.324')-alpha*Q('4.88')*p-14*e, Q('.10')-14*(S+e)]
assert all(x>y for x,y in zip(coefs,args('.002 .013 .017'),strict=True))
print('PASS near-optimal estimates on [3/7,4/9]',*[int(x*10**10) for x in coefs])
assert (1/b-1,1/a-1)==(lo,hi)
assert (1/hi-2,1/lo-2)==(Q(1,4),Q(1,3))
assert (3*b-2)**4==Q(1,10000)
assert 2*(-2)-(-1)*3==-1
assert Q(7,1)-10*Q(23,33)==(3*Q(23,33)-2)/3
count=0
for d in range(1,2049):
    for r in range((9*d+12)//13,7*d//10+1):
        s=d-r
        t=3*r-2*d
        u=7*d-10*r
        assert d+r==2*r+s and d==3*s+t and s+t==4*t+u
        assert 0<=u<=t and gcd(d,r)==gcd(s+t,t) and 10*t<=d<=13*t
        for q in (2,3,17):
            M=q*d**4+r**4+2*s**4-t**4+euclid(2*r-d,t)
            assert M==euclid(q*d+r,d)==q*d**4-r**4+euclid(d+r,r)
            squares(q*d+r,d,M)
        count+=1
print('PASS transfer checks on Euclidean scores',count,'pairs through degree 2048, 3 quotients')
for k in range(1,1001):
    d=10*k+3
    r=7*k+2
    assert 3*r-2*d==k and 7*d-10*r==1 and 2*r-d==4*k+1
for d,r in ((13,9),(10,7),(23,16),(33,23),(7,3),(9,4),(400,197)):
    n=2*d+r
    b=euclid(n,d)
    print('Euclidean example',n,d,'trace',b,'squares',squares(n,d,b))
print('PASS')

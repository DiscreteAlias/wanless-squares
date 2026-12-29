"""Standalone exact checks for the arithmetic argument and strengthened ceiling."""
from fractions import Fraction as R
from functools import cache
from math import gcd

@cache
def score(n,d):
    if d == 0: return 0
    q,r = divmod(n,d)
    return q*d**4+score(d,r)

@cache
def f(x):
    a,b = x.as_integer_ratio()
    return x-R(score(b,a),b**4)

def test_bound():
    # A polynomial identity of degree at most four at five distinct inputs.
    for i in range(5):
        s=R(i,8)
        u=11*s-4
        P=15*s*s-45*s**3+36*s**4+R(9,20)*(3*s-1)**4
        assert 20*11**3*(R(9,20)-P)==3*s*(20+26*u+(1068-483*u)*u*u)
        assert 3*s*(1-s)**2+3*s*(3*s-1)*(1-2*s)**2+R(9,20)*(3*s-1)**4==P
    assert 1068-483*R(3,2)==R(687,2) and 26**2<4*20*R(687,2)
    assert R(4,9)+R(9,20)/81==R(9,20)
    assert R(3,8)+R(9,20)/16 < R(9,20)
    assert f(R(0))==f(R(1))==0
    assert f(R(7,10))==R(4434,10000)
    assert 3*R(7,10)**2*R(3,10)+R(3,10)**4*R(9,20)==R(444645,10**6)
    best=R(0),R(0)
    count=0
    for b in range(2,201):
        for a in range(1,b):
            if gcd(a,b)>1: continue
            t=R(a,b)
            s=1-t
            v=(1/s)%1
            assert 0<=f(t)<R(9,20)
            assert t-t**3+t**4*f((1/t)%1)==f(t)
            assert f(s)-f(t)==2*t*s*(1-2*t)
            assert f(t)==3*t*t*s+s**4*f(v)
            if R(1,3)<s<=R(1,2):
                r=3-1/s
                assert f(t)==15*s*s-45*s**3+36*s**4+(3*s-1)**4*f((1/r)%1)
            best=max(best,(f(t),t))
            count+=1
    print(f'bound and recursions passed for {count:,} interior fractions through denominator 200')
    print('largest observed f(t)',best[0],'at',best[1])

def test_merge():
    count=0
    for b in range(2,151):
        # Use integral b^4 cost units. Here f(a/b)=(a*b^3-score(b,a))/b^4.
        D=[a*b**3-score(b,a) for a in range(b+1)]
        assert D[0]==D[-1]==0
        for a in range(1,b):
            for c in range(1,a+1):
                gap=D[a]+D[c]-D[(a+c)%b]
                if a+c>b:
                    extra=12*(b-a)*(b-c)*(a+c-b)*b
                    v=b-a
                else:
                    extra=0
                    v=c
                assert (gap-extra)*(b+4*v)>=v**3*b*(3*b-4*v)>0
                count+=1
    print(f'merge and quantitative lower bound passed for {count:,} pairs through common denominator 150')

if __name__=='__main__':
    test_bound()
    test_merge()

"""Additional exact tests of formulas, the two series, and the unsharpened assembly."""
from fractions import Fraction as Q
from functools import lru_cache
if not __debug__:raise RuntimeError('Please enable Python assertions')
def f(x):return Q(str(x))

@lru_cache(None)
def trace(n,d):
    """Score of the Euclidean graph, without assuming its optimality."""
    if not d:return 0
    if n>=2*d:
        blocks=n//d-1
        return blocks*d**4+trace(n-blocks*d,d)
    return d**4-(n-d)**4+trace(n,n-d)
def benchmark(d,r):
    s,t,u=d-r,3*r-2*d,5*d-7*r
    return r**4+2*s**4+2*t**4+u**4
def euclid(x,y):
    s=0
    while y:
        k,x=divmod(x,y)
        s+=k*y**4
        x,y=y,x
    return s
def construction():
    count=trip=0
    for d in range(1,1201):
        for r in range((7*d+9)//10,5*d//7+1):
            s,t,u=d-r,3*r-2*d,5*d-7*r
            assert 2*r<=5*s and 7*s<=3*r
            assert s+t==3*t+u and t<=s//2 and s<=3*t
            assert (5*t>=2*s)==(17*r>=12*d)
            assert euclid(d,r)>=benchmark(d,r)
            for q in (2,3,17):
                T=trace(q*d+r,d)
                assert T==q*d**4+euclid(d,r)
                assert T==q*d**4+r**4-s**4+trace(d,s)
                if 17*r>=12*d:
                    assert 0<=2*u<=t
                    assert T==q*d**4+r**4+2*s**4-t**4+trace(s+t,t)
                    trip+=1
                count+=1
    print("PASS Euclidean upper-interval examples",count,"including three steps",trip)
    for m in (1,2,29,10**6):
        for q in (2,3,7,103):
            assert trace((7*q+5)*m,7*m)==(2401*q+659)*m**4
            for k in range(2,502):
                d,r=(7*k+3)*m,(5*k+2)*m
                t,s=k*m,(2*k+1)*m
                assert 12*d<=17*r and 7*r<5*d
                assert trace(q*d+r,d)==q*d**4+r**4+2*s**4+2*t**4+k*m**4
    assert trace(19,7)==5461 and (5461-19*7*13)==4*933
    print('PASS 16 scales and quotients, 8000 family examples, 933 squares at (19,7)')

def pair(a,W,L,C,eta,tau,k,p,S,rho,g,xi,M,J,A,B,D):
    a,W,L,C,eta,tau,k,p,S,rho,g,xi,M,A,B,D=map(f,(a,W,L,C,eta,tau,k,p,S,rho,g,xi,M,A,B,D))
    assert (1-p+tau)*p>=2*eta
    assert g>=max(2*xi,W*(1+tau),W+xi)
    assert g-2*xi<=rho
    assert 1/(1-2*S)<f(1.04) and 2*f(1.04)**2<f(2.17)
    P=max(f(.8),f(.4)+W,W*(1+tau))
    R=4*(P-L+(C+W/f(.4))*eta)
    assert max((1-4*k)/tau,R)*eta+f(1e-9)<=S
    base=C+f(1.60)
    assert 0<g-M<=M and base+W*(1/(g-M)+1/M)+1/rho<J
    if a==Q(5,7):
        t=g-W
        assert rho+t>=g and rho>=W and 2*t<=g
        assert 1/t+1/W<=f(5.4) and 1/(t*W)<=6
        assert base+f(5.4)*W+f(2.17)*rho+f(2.08)+6*rho<J
        cp=k-p*p/4-f(1.10)*S
        rest=0
    else:
        t=min(rho,g-W)
        assert base+2*W/t+f(2.17)*rho+f(2.08)+rho/t**2<J
        cp=k-p*p/4
        rest=f(1.10)*p
    ce=1+L-g-J*eta-rest
    ci=1-rho-J*(S+eta)-rest
    assert cp>=A and ce>=B and ci>=D
    print("PASS unsharpened error, worst coefficients rounded down",a,*(int(i*10**8) for i in (cp,ce,ci)),"in units 1e-8")
if __name__=='__main__':
    construction()
    pair(Q(5,7),.651,-.055,3.5,.001,.2,.14,.0017,.004450001,.89,.91,.011,.78,18,.135,.017,.011)
    pair(Q(3,7),.802,Q(19,49),2.5,.0026,.56,.0024,.0034,.00916,.80,1.28,.24,.802,15,.002,.03,.015)
    pair(Q(1,2),.754,.25,2.5,.002,.29,.17,.0032,.00733,.825,1.18,.18,.754,17,.15,.03,.01)

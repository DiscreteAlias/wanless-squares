"""Recover the removal polynomial from crossing and diagonal contributions."""
import sympy as sy
if not __debug__:
    raise RuntimeError("Assertions required")
from itertools import product
u,v,w=sy.symbols('u v w')
t=w/8
ends=0,t,sy.Rational(1,4),sy.Rational(1,2),sy.Rational(2,3),1
def local(a,b,i,j):
    # minimum in exterior degree h after using the chosen integrated saving
    # h_max = 1-max(t,b); lower low-line correction kept only on small/small sections
    h_max=1-(t if j==0 else b)
    if i<=2:
        bound=1-a-(1-3*a/2)*h_max + a*(h_max-b)/2
        return 1,bound+(a/4 if max(i,j)<2 else 0)
    h=h_max if i==3 else 0
    return 1-a,1-a-(1-3*a/2)*h
def bernstein(p,k):
    return sum(c*sy.prod(sy.binomial(ki,e)/sy.binomial(2,e) for ki,e in zip(k,exp)) for exp,c in p.terms())
coeffs=[]
for i,j in product(range(5),repeat=2):
    a=ends[i]+u*(ends[i+1]-ends[i]);b=ends[j]+v*(ends[j+1]-ends[j])
    ca,ra=local(a,b,i,j);cb,rb=local(b,a,j,i)
    for r,s in product([0,1],repeat=2):
        # Combine the crossing upper bounds directly with the expansion at the deleted block.
        crossing=2*(r+s)*(1-t)-2*r*ca*(ra-2*t+s*a*b)-2*s*cb*(rb-2*t+r*a*b)
        diagonal=-4+2*(a+b)+2*t-4*a*b+(t if min(i,j)>2 else a*b)
        gap=(2*(1-t) if r+s<2 else 2*t*(1+t))*(r+s-1)-diagonal-crossing
        if r+s==2 and min(i,j)<3 and max(i,j)==4:
            gap-=2*(1-(a if i==4 else b)-t)**2
        p=sy.Poly(gap,u,v,w)
        assert max(p.degree_list())<=2
        coeffs.extend(bernstein(p,k) for k in product(range(3),repeat=3))
print('coefficients',len(coeffs),'zeros',coeffs.count(0),'minimum nonzero',min(c for c in coeffs if c))
assert min(coeffs)==0 and len(coeffs)==2700
assert coeffs.count(0)==131 and min(c for c in coeffs if c)==sy.Rational(1,96)

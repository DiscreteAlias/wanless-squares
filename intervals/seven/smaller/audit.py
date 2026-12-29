"""A second orbit enumeration and power-basis check for the same cases."""
import events as A
from check import D,verify
from math import comb,lcm
from fractions import Fraction as F

def run(data,side,e,b,cap,co):
    a,z=side
    u=A.Poly(0,1)
    n=a+(z-a)*u
    d=len(co)-1
    terms=[D*b*n**4,-D*n**8]
    cols=list(data[:2])
    for k,w in enumerate(co):
        cols.extend(A.collect(data,(*w,[])))
        lam=comb(d,k)*u**k*(1-u)**(d-k)
        terms.extend(lam*q for q in (n**4,n**3,n**2,cap*n**2,e*n**2,b))
    scale=lcm(*(F(c).denominator for p in terms for c in p.v))
    A.require(max(len(p.v) for p in terms)<=9,'degree')
    tab=list(zip(*[tuple(int(c*scale) for c in p.v)+(0,)*(9-len(p.v)) for p in terms],strict=True))
    polys=[tuple(sum(x*y for x,y in zip(row,c,strict=True)) for row in tab) for c in zip(*cols,strict=True)]
    minval,where,fail=A.local((polys,D*scale),data,1)
    A.require(minval>0 and fail==0,'failure')
    return minval,(9 if a!=z else 1)*1053
if __name__=='__main__':verify(run,A.ledger([]))

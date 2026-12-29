"""Exact column sums in homogeneous Bernstein form, with variable ratio."""
import json
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / 'three-eighths'
sys.path.insert(0,str(BASE))
import bounds
from bounds import law, require

D = 10**9


def vector(name, side):
    a = json.loads((HERE / (name+'-'+side+'.json')).read_text())
    require(type(a) is list and all(type(x) is int for x in a),'vector')
    return D,a


def term(k,*factors):
    # Coordinates (1-t,t). Return the coefficients without the binomial divisors.
    require(len(factors)<=8,'degree')
    row = [Q(k)]
    for l,r in list(factors)+[(1,1)]*(8-len(factors)):
        row = [l*x+r*y for x,y in zip(row+[0],[0]+row)]
    return row


def total(*rows):
    return [sum(x) for x in zip(*rows,strict=True)]


def terms(n, a, side, e, z, m, w, wide):
    r = tuple(1-2*x for x in a)
    s = tuple(3*x-1 for x in a)
    h = s if side=='left' else tuple(2-5*x for x in a)
    loss = Q('2.2')*z*e if wide else 2*e*e+8*e**3/3

    def target(c,*more):
        return total(term(c*(m-loss),*more),term(2*c,*more,*([a]*4)),
                     *(term(c,*more,*([f]*4)) for f in (r,s,h)))

    n4 = [n]*4
    yield total(target(D,*n4),term(-1,*n4),term(-Q(w,D)))
    yield term(-D,*([n]*8))
    for d in ((1,0),(0,1)):
        yield term(-1,d,*n4)
        yield term(-1,d,n,n,n)
        yield term(-1,d,n,n)
        yield term(z-1,d,n,n)
        yield term(1,d,*n4)
        yield term(1,d,*n4)
        yield total(term(-1,d,n,n,n),term(e,d,n,n))
        yield term(-1,d,*n4)
        yield target(1,d)
        yield term(-1,d,*n4)


def check(data,name,side):
    bounds.read = original
    center = list(bounds.corners(name))
    bounds.read = lambda key: vector(key,side)
    ends = list(bounds.corners(name))
    a = (Q(3,8),Q('.37495' if side=='left' else '.37505'))
    out = []
    extra = bounds.extra_event()
    for item,other in zip(center,ends,strict=True):
        n0,e,z = item[:3]
        m = n0-a[0]
        n = tuple(m+x for x in a)
        blocks = []
        for corner in (item,other):
            _,_,_,_,den,f,k,edge,rect,h = corner
            scale = D//den
            require(scale*den==D,'scale')
            arr = law.assemble(data,f,k,edge,rect)
            if not blocks:
                blocks = list(arr[:2])
            blocks.extend([[scale*r for r in row] for row in arr[2:]])
            blocks.append([scale*h*r for r in extra])
        w = max(10*max(item[8]),max(other[8]))
        polys = terms(n,a,side,e,z,m,w,len(center)==4)
        coeffs = []
        for j,vs in enumerate(zip(*polys,strict=True)):
            den = lcm(*(x.denominator for x in vs))
            vals = [int(x*den) for x in vs]
            scores = [sum(v*x for v,x in zip(vals,row,strict=True))
                      for row in zip(*blocks,strict=True)]
            require(len(scores)==1053 and min(scores)>0,(name,side,e,z,j,float(min(scores)/(den*D))))
            coeffs.append(min(Q(x,den*D*mass*comb(8,j)) for x,mass in zip(scores,blocks[0],strict=True)))
        require(len(coeffs)==9,'coefficients')
        out.append(min(coeffs))
    print(name,side,len(out)*9477,'minimum x 10^12',min(out)*10**12//1,flush=True)
    return len(out)*9477


original = bounds.read
if __name__=='__main__':
    data = law.build()
    n = sum(check(data,key,side) for key in bounds.SPEC for side in ('left','right'))
    require(n==303264,'coverage')

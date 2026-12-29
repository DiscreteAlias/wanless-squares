"""Integer column sums at the outer corners and on the entire deep interval."""
import json
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / 'three-eighths'))
import bounds
from bounds import law, require

D = 10**9
T = Q(4276,14641)
N = Q(30,11)
bounds.SPEC.update({
    'large': (N, '.02 .11', '0 .12', 2+T, None),
    'larger': (N, '.11 .26', '0 .12', 2+T, None),
    'dense': (N, '0 .02', '.024', 2+T, '.042'),
    'bottom': (N-1, '.0015 .002', '', 1+T, '.0041'),
    'medium': (N-1, '.002 .006', '', 1+T, '.0122'),
    'upper': (N-1, '.006 .046', '', 1+T, '.1'),
})


def read(name):
    vals = json.loads((HERE / (name+'.json')).read_text())
    require(type(vals) is list and all(type(x) is int for x in vals),name)
    return D,vals


def controls(c, n=0, target=False):
    # Homogenize to degree 8 with side mass and affine target.
    left, right = Q(19,8), Q(119,50)
    b = Q(2093,1024) - Q('.0044')
    factors = [(left,right)]*n
    if target:
        factors.append((b,b+Q(3,400)))
    factors += [(1,1)]*(8-len(factors))
    values = [Q(c)]
    for l,h in factors:
        values = [l*x+h*y for x,y in zip(values+[0],[0]+values)]
    return values


def deep(data):
    _, w = read('deep')
    require(len(w)==3338,'deep vector')
    f,k,r,h = w[:2701],w[2701:3237],w[3237:3250],w[3250:]
    require(min(f[:2576]+k+r)>=0, 'sign')
    items = law.assemble(data,f,k,h,r)
    mass = [u-v-z for u,v,z in zip(controls(D,4,True),controls(1,4),
                                    controls(Q(max(r),D)),strict=True)]
    rows = [mass, controls(-D,8), controls(-1,4), controls(-1,3), controls(-1,2),
            controls(-Q('.963'),2), controls(1,4), controls(1,4),
            controls(-1,3), controls(-1,4), controls(1,0,True)]
    minima = []
    for i,values in enumerate(zip(*rows,strict=True)):
        denom = lcm(*(x.denominator for x in values))
        terms = [int(x*denom) for x in values]
        raw = [sum(x*z for x,z in zip(terms,orb,strict=True))
               for orb in zip(*items,strict=True)]
        require(len(raw)==1053 and min(raw)>0, ('deep',i,min(raw)))
        minima.append(min(Q(x,denom*D*m*comb(8,i)) for x,m in zip(raw,items[0],strict=True)))
    print("deep minimum x 10^12",min(minima)*10**12//1)


if __name__=='__main__':
    data = law.build()
    bounds.read = read
    for name in ['large','larger','dense','bottom','medium','upper']:
        bounds.check(data,name)
    deep(data)

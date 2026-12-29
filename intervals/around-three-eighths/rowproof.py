"""Independent row enumeration and exact interpolation at nine sample ratios."""
from fractions import Fraction as Q
from json import loads
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / 'three-eighths'
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(HERE.parent / 'eight-elevenths'))
from checkrows import events, inventory, project, require
from rowcheck import interpolate


def weights(key,side):
    file = HERE / (key+'-'+side+'.json') if side else BASE / (key+'.json')
    numbers = loads(file.read_text())
    wide = key in ('first','second')
    low = key=='low'
    length = 12065 if wide else 6039 if low else 5503+2*(key=='near')
    require(type(numbers) is list and len(numbers)==length and
            all(type(x) is int for x in numbers),file.name)
    w = numbers if side else [x*10 for x in numbers]
    for j in range(2 if wide else 1):
        for i in range(2):
            start = (2*j+i)*2701
            f = w[start:start+2701]
            if wide:
                k = w[10804+536*i:11340+536*i]
                edge,rect = w[11876+88*j:11964+88*j],w[-13:]
            else:
                off = 5938 if low else 5402
                k = w[5402:5938] if low else [0]*536
                rect,edge = w[off:off+13],w[off+13:off+101]
            extra = w[5503+i] if key=='near' else 0
            require(min(f[:2576]+k+rect+[extra])>=0,'sign')
            yield (f,k,edge,rect),extra


def transformed(side, whole, e, z, w):
    # Apply the evaluation and interpolation maps to the linear functional first.
    pts = []
    for i in range(9):
        t = Q(i,8)
        a = Q(3,8) + (-1 if side=='left' else 1)*t/20000
        n = whole+a
        b1 = 1-2*a
        b2 = a-b1
        score = whole+2*a**4+b1**4+b2**4+min(b1-b2,b2)**4
        loss = Q(11,5)*z*e if z is not None else e**2*(2+Q(8,3)*e)
        b = score-loss
        cap = 1-z if z is not None else Q('.97') if whole==2 else 1
        gap = b-Q(1,10**9)*(1+Q(w,10**9)/n**4)
        coeffs = [gap,-n**4]
        for blend in (1-t,t):
            factors = [1/n**2,1/n,1,cap/n**2,-1,(n-e)/n**2,-1,-b/n**4,1,1]
            coeffs.extend(-blend*h/10**9 for h in factors)
        pts.append([n**4*x for x in coeffs])
    for line in interpolate():
        coeff = [sum(x*y for x,y in zip(values,line,strict=True)) for values in zip(*pts,strict=True)]
        den = lcm(*(x.denominator for x in coeff))
        yield den,[int(den*x) for x in coeff]


def replay(name,side,whole,deficits,extra):
    center, outer = weights(name,None),weights(name,side)
    caps = [0,Q(1,10)] if name in ('first','second') else [None]
    points = [(Q(e),z) for z in caps for e in deficits.split()]
    mins = []
    for (e,z),(w0,x0),(w1,x1) in zip(points,center,outer,strict=True):
        w = max(max(w0[3]),max(w1[3]))
        lines = [(*r[:2], *project(w0,r), x0*h, *project(w1,r), x1*h)
                 for r,h in zip(inventory(),extra,strict=True)]
        require(len(lines)==1053,'orbits')
        for denom,cf in transformed(side,whole,e,z,w):
            result = [sum(x*y for x,y in zip(cf,line,strict=True)) for line in lines]
            require(min(result)>0,(name,side,e,z))
            mins.append(min(Q(x,denom*line[0]) for x,line in zip(result,lines,strict=True)))
    count = len(mins)*1053
    print(name,side,count,'minimum x 10^12',min(mins)*10**12//1,flush=True)
    return count


if __name__=='__main__':
    extra = events()
    tests = [('first',2,'.03 .085'), ('second',2,'.085 .332'),
             ('low',2,'0 .03'), ('near',1,'.00585 .007'),
             ('middle',1,'.007 .012'), ('far',1,'.012 .06')]
    total = sum(replay(key,side,m,es,extra) for key,m,es in tests for side in ('left','right'))
    require(total==303264,'coverage')

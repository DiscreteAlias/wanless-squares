"""Column orbit sums and homogeneous expansion on each closed parameter piece."""
import gzip
import json
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'three-eighths'))
from bounds import extra_event, law, require

EPS = Q('1e-9')
X = Q(5,7),Q(8,11)
Y = Q(3,8),Q(2,5)
Z = Q(1,2),Q(2,3)
DEEP = Q(3,8),Q('.406')
CASES = {
    'high1X': (X, 2, '.02 .11', '0 .12'),
    'high2X': (X, 2, '.11 .26', '0 .12'),
    'lowX': (X, 2, '0 .02', '.024'),
    'aX': (X, 1, '.0015 .002', ''),
    'bX': (X, 1, '.002 .006', ''),
    'cX': (X, 1, '.006 .046', ''),
    'high1Y': (Y, 2, '.03 .085', '0 .1'),
    'high2Y': (Y, 2, '.085 .33', '0 .1'),
    'lowY': (Y, 2, '0 .03', '.03'),
    'aY': (Y, 1, '.00585 .007', ''),
    'bY': (Y, 1, '.007 .012', ''),
    'cY': (Y, 1, '.012 .06', ''),
    'deep': (DEEP, 2, '0', '.037'),
    'bridge': (Z, 2, '.018 .125', 'e'),
}


def scale(c,row):
    return [c*x for x in row]


def total(*rows):
    return [sum(t) for t in zip(*rows,strict=True)]


def expand(*factors):
    require(len(factors)<=8,'power')
    ans = [Q(1)]
    for l,h in list(factors)+[(1,1)]*(8-len(factors)):
        ans = [l*x+h*y for x,y in zip(ans+[0],[0]+ans)]
    return ans


def model(key):
    # (coefficient, intercept, slope) means coefficient*(intercept+slope*x)^4.
    if key.endswith('X'):
        return [(1,0,1),(2,1,-1),(1,-2,3),(1,3,-4),(1,-5,7)]
    if key=='bridge':
        return [(1,0,1),(1,1,-1),(1,-1,2)]
    terms = [(2,0,1),(1,1,-2),(1,-1,3),(1,2,-5)]
    if key=='deep':
        terms.append((-Q('.0012'),1,1))
    return terms


def price(key,e,z):
    if key=='bridge':
        return 2*e**2*(1+e)
    if key.startswith('high'):
        return Q(9,4)*z*e
    if key in ('lowX','lowY'):
        return Q('.042' if key=='lowX' else '.063')*e
    return 2*e**2+8*e**3/3


def unpack(w,key,es,zs):
    require(type(w) is list and all(type(x) is int for x in w),'weights')
    it = iter(w)

    def take(n):
        return [next(it) for _ in range(n)]

    fixed = [take(2701) for _ in zs or [0] for _ in es]
    if len(zs)==2:
        caps,edge,rect = [take(536) for _ in es],[take(88) for _ in zs],take(13)
    else:
        caps,rect,edge = [take(536) if zs else [0]*536]*len(es),take(13),[take(88)]
    extra = take(len(es)) if key=='aY' else [0]*len(es)
    require(not list(it),'trailing data')
    require(min(min(b[:2576]) for b in fixed)>=0 and min(map(min,caps))>=0
            and min(rect+extra)>=0,'sign')
    return fixed,caps,edge,rect,extra


def verify(data,extra,case):
    key,D,controls = case['name'],case['D'],case['w']
    require(type(D) is int and D>0 and type(controls) is list and controls,'format')
    d = len(controls)-1
    x = Q(case['lo']),Q(case['hi'])
    (a,b),q,es,zs = CASES[key]
    require(a<=x[0]<x[1]<=b,'domain')
    es = list(map(Q,es.split()))
    zs = list(map(Q,zs.split())) if zs!='e' else [Q(0)]
    n = tuple(q+r for r in x)
    rows = [unpack(w,key,es,zs) for w in controls]
    count,minimum = 0,None

    def p(k):
        return expand(*([n]*k))

    for j,z in enumerate(zs or [Q(0)]):
        for i,e in enumerate(es):
            def target(k):
                out = [scale(q-price(key,e,z),p(k))]
                for c,l,r in model(key):
                    h = tuple(l+r*t for t in x)
                    out.append(scale(c,expand(*([n]*k+[h]*4))))
                return total(*out)

            start = [scale(D,total(target(4),scale(-EPS,p(4)))),scale(-D,p(8))]
            terms = [scale(-1,p(4)),scale(-1,p(3)),scale(-1,p(2)),
                     scale((e if key=='bridge' else z)-1,p(2)),p(4),p(4),
                     total(scale(e,p(2)),scale(-1,p(3))),scale(-1,p(4)),target(0),
                     scale(-1,p(4)),scale(-EPS,p(0))]
            coeff = []
            for line in start:
                for _ in range(d):
                    line = [u+v for u,v in zip(line+[0],[0]+line)]
                coeff.append(line)
            raw = []
            for k,(fixed,caps,edges,rect,h) in enumerate(rows):
                arrays = law.assemble(data,fixed[j*len(es)+i],caps[i],edges[j],rect)
                if not k:
                    raw.extend(arrays[:2])
                raw.extend(arrays[2:])
                raw.extend([scale(h[i],extra),scale(max(rect),arrays[0])])
                coeff.extend([[0]*k+scale(comb(d,k),line)+[0]*(d-k) for line in terms])
            common = lcm(*(c.denominator for line in coeff for c in line))
            orbits = list(zip(*raw,strict=True))
            require(len(orbits)==1053,'orbit count')
            for k,line in enumerate(zip(*coeff,strict=True)):
                divisor = common*D*comb(d+8,k)
                nonzero = [(t,int(common*c)) for t,c in enumerate(line) if c]
                for index,orbit in enumerate(orbits):
                    v = sum(orbit[t]*c for t,c in nonzero)
                    require(v>0 and orbit[0]>0,(key,x,e,z,index,k,v))
                    gap = v*10**12//(divisor*orbit[0])
                    minimum = gap if minimum is None else min(gap,minimum)
                    count += 1
    require(count==1053*(d+9)*len(es)*max(1,len(zs)),'number of tests')
    print(key,*x,count,minimum,flush=True)
    return x,count


def main():
    keys = sorted(CASES) if not sys.argv[1:] else sorted(set(sys.argv[1:]))
    data,extra = law.build(),extra_event()
    total_count,pieces = 0,0
    for key in keys:
        expected,end = CASES[key][0]
        for file in sorted((HERE/'weights').glob(key+'-*.json.gz')):
            item = json.loads(gzip.decompress(file.read_bytes()))
            require(item['name']==key,'wrong family')
            (left,right),count = verify(data,extra,item)
            require(left==expected,('gap or overlap',key,left,expected))
            expected = right
            total_count += count
            pieces += 1
        require(expected==end,('incomplete',key,expected,end))
    print('PASS',len(keys),'comparisons',pieces,'pieces',total_count,'coefficients')


if __name__=='__main__':
    main()

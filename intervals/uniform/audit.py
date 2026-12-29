"""Second exact certificate calculation. Python 3.11+ and the accompanying draws.py.
Run python3 -B audit.py [--full] file.json [...]. No LP or search code imported.
"""
import argparse
import json
from fractions import Fraction as F
from functools import cache
from itertools import chain
from math import comb, lcm
from pathlib import Path
from draws import events, project, ensure, size

TOL = F(1, 10**9)
SCALE = 10**12
LENGTH = {'high':12065, 'low':6039, 'reg':3338, 'dense':3338, 'crop':5503, 'narrow':5503, 'coarse':5503, 'fine':5503,
          'res':5503, 'sub':5503, 'tiny':5503}

def decode(name, vec, i, j):
    # Bounds on the length were checked independently on reading each row.
    start = 2701 * (2*j+i)
    terms = vec[start:start+2576], vec[start+2576:start+2701]
    if name == 'high':
        return (*terms, vec[10804+536*i:11340+536*i],
                vec[11876+88*j:11964+88*j], vec[12052:])
    cap = vec[-637:-101] if name in ('reg', 'dense', 'low') else [0]*536
    return (*terms, cap, vec[-88:], vec[-101:-88])

def corners(name):
    # Each corner is (e-index, Z-index, mass shortfall e, kernel cap, penalty).
    if name == 'high':
        for i in range(2):
            e = F([2,33][i],100)
            for j in range(2):
                z = F(j,8)
                yield i,j,e,1-z,F(9,4)*e*z
    elif name in ('reg','dense'):
        yield 0,0,F(0),F(489,500),F(0)
    else:
        first,last,slope = {
            'low': (0,400,F(21,500)),
            'crop': (90,440,F(1,20)),
            'narrow': (50,440,F(1,20)),
            'coarse': (100,920,F(1,10)),
            'fine': (20,100,F(11,1000)),
            'res': (14,920,F(1,10)),
            'sub': (11,14,F(29,20000)),
            'tiny': (0,11,F(0)),
        }[name]
        for i in range(2):
            e = F([first,last][i],20000)
            yield i,0,e,(F(122,125) if name == 'low' else F(1)),slope*e

def dot(left, right):
    return sum(a*b for a,b in zip(left, right, strict=True))

def ints(rows):
    scale = lcm(*(a.denominator for row in rows for a in row))
    return [[a.numerator*(scale//a.denominator) for a in row] for row in rows],scale

@cache
def transform(n):
    # Cardinal-polynomial interpolation at j/n, returned as a matrix mapping
    # samples to degree-n Bernstein controls. Include a fresh node as a check.
    card = []
    for j in range(n+1):
        v = [F(1)]
        for h in range(n+1):
            if h != j:
                v = [(n*a-h*b)/(j-h) for a,b in zip([0]+v,v+[0])]
        card.append(v)
    def row(monomial):
        return [dot(monomial, c) for c in card]
    controls = [row([F(comb(k,h),comb(n,h)) for h in range(n+1)]) for k in range(n+1)]
    extra = F(1,n+1)
    audit = row([extra**h for h in range(n+1)])
    return *ints(controls),audit,extra

def coefficients(d, n, sample):
    # Clear denominators across all nodes. Integer h[j] encodes n^d times
    # Bernstein control j's contribution to the sample at node k/n.
    grid = [[v for v in sample(F(k,n))] for k in range(n+1)]
    values,den = ints(grid)
    basis,bs,audit,extra = transform(n)
    h = [[comb(d,j)*k**j*(n-k)**(d-j) for j in range(d+1)] for k in range(n+1)]
    ss = [[a*n**d for a in row[:2]]+[a*m for m in hk for a in row[2:]]
          for row,hk in zip(values,h,strict=True)]
    columns = list(zip(*ss,strict=True))
    denom = den*n**d
    # The reconstruction must agree at a point absent from the interpolation grid.
    a,ad = ints([audit])
    v = sample(extra)
    test = [*v[:2], *(comb(d,j)*extra**j*(1-extra)**(d-j)*m
                    for j in range(d+1) for m in v[2:])]
    ensure(all(dot(col,a[0])*t.denominator == t.numerator*ad*denom
               for col,t in zip(columns,test,strict=True)), 'extra interpolation node')
    # Drop known zero coefficients before multiplying by the orbit data.
    for row in basis:
        coeff = [dot(row,col) for col in columns]
        yield [(k,t) for k,t in enumerate(coeff) if t],denom*bs

def sample(t, lo, hi, name, large, D, R, e, cap, penalty):
    r = lo+t*(hi-lo)
    q = 2 if name in ('reg','dense','low','high') else 1
    N = q+r
    d = len(R)-1
    rho = sum(comb(d,k)*t**k*(1-t)**(d-k)*u for k,u in enumerate(R))
    y = 1/r-1 if large else r
    small = 2*y**4+3*(1-2*y)**4
    bound = q+(r**4*(1+small) if large else small)-penalty
    if name in ('dense','crop'): bound -= F(11,10000)
    if name == 'narrow': bound -= F(42,100000)
    if name == 'tiny':
        bound = F(629,500)
    # D times the orbit size times N^4 times slack, including the rectangle
    # correction rho/D and strict tolerance. Order matches draws.project.
    return [D*N**4*bound-TOL*(D*N**4+rho),-D*N**8,
            -N**4,-N**3,-N**3*(1-N),-N**2,-N**2*(1-N),-N**2*(1-N)**2,
            -cap*N**2,N**4,-N**2*(N-e),N**4,bound,-N**4]

def check(data, case, degree='padded'):
    name = case['name']
    lo,hi = [F(case[k]) for k in ('lo','hi')]
    ensure(0 < lo <= hi < 1 and (hi<F(1,2) or lo>=F(1,2)), 'invalid interval')
    large = lo>=F(1,2)
    ensure(name in LENGTH,'unknown witness')
    ensure(name in ('high','low') or large==(name in ('res','sub','tiny')),'wrong branch')
    D = case['D']
    controls = case['w']
    ensure(type(D) is int and D>0,'nonpositive divisor')
    ensure(type(controls) is list and len(controls)>0,'empty weights')
    for w in controls:
        ensure(type(w) is list and len(w)==LENGTH[name] and all(type(k) is int for k in w),
               'witness format')
    d = len(controls)-1
    n = d+8 if degree=='padded' else max(8,d+4)
    count = 0
    minimum = None
    for i,j,e,cap,penalty in corners(name):
        grouped = [decode(name,row,i,j) for row in controls]
        R = [max(group[-1]) for group in grouped]
        ledger = list(chain.from_iterable(project(data,g) for g in grouped))
        orbits = list(zip(*data[:2],*ledger,strict=True))
        ensure(len(orbits)==size, 'wrong orbit count')
        def evaluate(t):
            return sample(t,lo,hi,name,large,D,R,e,cap,penalty)
        for pos,(coeff,s) in enumerate(coefficients(d,n,evaluate)):
            scale = D*s
            for index,orbit in enumerate(orbits):
                a = sum(v*orbit[k] for k,v in coeff)
                if a<=0:
                    raise ValueError(('nonpositive',name,lo,hi,i,j,pos,index,a))
                floor = a*SCALE//(scale*orbit[0])
                if minimum is None or floor < minimum:
                    minimum = floor
                count += 1
    ensure(count == size*(n+1)*{'reg':1,'dense':1,'high':4}.get(name,2),'count')
    print(name,lo,hi,count,minimum,flush=True)
    return name,lo,hi,count,minimum

def coverage(cases):
    for names,start,stop in [
        (('reg','dense','crop','narrow'),F(3,7),F(559,1250)),
        (('low','high','coarse','fine'),F(3,7),F(197,400)),
        (('low','high','res','sub','tiny'),F(9,13),F(7,10))]:
        for name in names:
            nxt = start
            for lo,hi in sorted((l,h) for nm,l,h,_,_ in cases if nm==name):
                if lo <= nxt < hi:
                    nxt = hi
            ensure(nxt>=stop,('uncovered interval',name,nxt,stop))
    print('PASS closed interval coverage')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('files',nargs='+',type=Path)
    parser.add_argument('--pieces',action='store_true',help='one JSON object in each file')
    parser.add_argument('--full',action='store_true',help='check coverage of all target intervals')
    parser.add_argument('--degree',choices=['padded','tight'],default='padded',
                        help='degree d+8 or max(8,d+4)')
    args = parser.parse_args()
    data = events()
    report = []
    print('name lo hi count floor(10^12 times minimum corrected scaled control)')
    for path in args.files:
        dataset = json.loads(path.read_text())
        if args.pieces:
            dataset = [dataset]
        ensure(type(dataset) is list and dataset,'empty case list')
        for case in dataset:
            report.append(check(data,case,args.degree))
    if args.full:
        coverage(report)
    print('PASS',len(report),'pieces,',sum(row[3] for row in report),'controls')
if __name__ == '__main__':
    main()

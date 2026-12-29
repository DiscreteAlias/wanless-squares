"""Sharp bound and equality check at side 8/3. Python standard library only."""
from fractions import Fraction as Q
from math import isqrt, lcm
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bounds
from bounds import law, require

N = Q(8,3)
B = Q(20,9)
bounds.SPEC.update({
    "tail": (N, ".005 .18", "", B, ".295"),
    "thirds1": (N, ".095 .24", "0 .122", B, None),
    "thirds2": (N, ".24 .445", "0 .122", B, None),
})


def sharp(data):
    item = json.loads((HERE / 'sharp.json').read_text())
    d, v = item['D'], [0]*5503
    require(type(d) is int and d > 0, "denominator")
    previous = -1
    for i,x in item['nz']:
        require(type(i) is type(x) is int and previous < i < len(v) and x, "entry")
        v[i],previous = x,i
    rect,edge = v[-101:-88],v[-88:]
    p = 1/N
    for i,e in enumerate([Q(0), Q(1,200)]):
        fixed = v[2701*i:2701*(i+1)]
        b = B - Q(59,200)*e
        require(min(rect+fixed[:2576]) >= 0, "sign")
        arrays = law.assemble(data, fixed, [0]*536, edge, rect)
        coeff = [b*d,-N**4*d,-1,-p,-p*p,0,0,1,-(p-e*p*p),-1,b*p**4]
        scale = lcm(*(x.denominator for x in coeff))
        factors = [int(x*scale) for x in coeff]
        diff = [sum(x*y for x,y in zip(factors,row,strict=True))
                for row in zip(*arrays,strict=True)]
        require(len(diff)==1053 and min(diff)>=0, "sharp affine bound")
        zero = [k for k,x in enumerate(diff) if x==0]
        require(len(zero)==(361 if not i else 0), "support size")
        if not i:
            support = zero
        minimum = min(Q(x,m*d*scale) for x,m in zip(diff,arrays[0],strict=True) if x)
        print("sharp", e, "zeros", len(zero), "positive minimum x 10^12", minimum*10**12//1)
    return support


def rank(data, support):
    # At T=20/9 and e=0 these rows all have zero expectation.
    _,_,fixed,_,_,edge,old_edge,hit,old_rectangle = data
    prime = 1000003
    require(all(prime % k for k in range(2, isqrt(prime)+1)), "modulus")
    pivots = {}
    equations = []
    for a,b,c in fixed:
        equations.append([(64,a),(24,b),(9,c)])
    for h,o in zip(edge,old_edge,strict=True):
        equations.append([(8,h),(-3,o)])
    for h,o in zip(hit,old_rectangle,strict=True):
        equations.append([(1024,h),(-45,o)])
    for terms in equations:
        row = [sum(k*a.get(i,0) for k,a in terms) % prime for i in support]
        for j, val in enumerate(row):
            if val == 0:
                continue
            if j not in pivots:
                inv = pow(val,-1,prime)
                pivots[j] = [(k, (inv*row[k]) % prime)
                             for k in range(j,len(row)) if row[k]]
                break
            for k,x in pivots[j]:
                row[k] = (row[k]-val*x) % prime
    require(len(pivots)==360, "rank")
    print("PASS restricted rank", len(pivots), "modulo", prime)


if __name__ == '__main__':
    data = law.build()
    rank(data, sharp(data))
    for name in ('tail','thirds1','thirds2'):
        bounds.check(data, name)

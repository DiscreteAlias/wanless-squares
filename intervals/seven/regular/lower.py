"""Exact coefficient check for the regular extension, adapted from R21. Python 3.10+.
Usage: python3 lower.py [directory-with-law.py]
The terminal directory must contain the R21 event enumerator law.py.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb, lcm
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,sys.argv[1] if len(sys.argv)>1 else str(HERE.parent))
import law
D=10**12
def require(ok,what):
    if not ok:raise ValueError(what)
def prod(*factors):
    """Coefficients of a homogeneous polynomial in U, V."""
    values=[F(1)]
    for l,r in factors:
        values=[l*a+r*b for a,b in zip(values+[0],[0]+values)]
    return values
def check(data,weights,lo,hi):
    require(isinstance(weights,list) and len(weights)==7,'sixth degree weights')
    d=6; degree=d+4
    x=(lo,hi); N=tuple(2+z for z in x)
    y=tuple(1-z for z in x); w=tuple(2*z-1 for z in x)
    cap=F('.978')
    one=(F(1),F(1))
    raw=[];terms=[]
    def form(k,*factors):
        require(len(factors)<=k,'degree bound')
        return prod(*factors,*([one]*(k-len(factors))))
    def benchmark(k,*args):
        # b = 2 + 2x^4 + 3(2x-1)^4.
        xs=[form(k,*args,*([z]*4)) for z in (one,x,y,w)]
        return [2*a+2*b+3*d for a,b,c,d in zip(*xs,strict=True)]
    for j,v in enumerate(weights):
        require(isinstance(v,list) and len(v)==3338 and all(type(t)==int for t in v),'3338 integer multipliers')
        require(min(v[:2576]+v[2701:3250])>=0,'negative multiplier')
        rows=law.assemble(data,v[:2701],v[2701:3237],v[3250:],v[3237:3250])
        if j==0:
            raw.extend(rows[:2])
            terms.extend([[D*a for a in benchmark(degree,N,N,N,N)],[-D*a for a in form(degree,*([N]*8))]])
        raw.extend(rows[2:])
        def lift(m,*factors):
            return [0]*j+[m*comb(d,j)*a for a in form(4,*factors)]+[0]*(d-j)
        terms.extend([lift(-1,N,N,N,N),lift(-1,N,N,N),lift(-1,N,N),
                      lift(-cap,N,N),lift(1,N,N,N,N),
                      lift(1,N,N,N,N),lift(-1,N,N,N),
                      lift(-1,N,N,N,N),[0]*j+[comb(d,j)*t for t in benchmark(4)]+[0]*(d-j)])
    scale=lcm(*(F(x).denominator*comb(degree,k) for t in terms for k,x in enumerate(t)))
    matrix=[[int(scale*F(a)/comb(degree,k)) for a in line] for k,line in enumerate(zip(*terms,strict=True))]
    worst=None
    for i,row in enumerate(zip(*raw,strict=True)):
        controls=[sum(a*b for a,b in zip(line,row,strict=True)) for line in matrix]
        low=(F(min(controls),scale*D*row[0]),i)
        if worst is None or low<worst:worst=low
    print('Minimum scaled slack',str(worst[0]),'on orbit',worst[1],'floor times 10^12',worst[0]*D//1,flush=True)
    require(worst[0]>F('0.001'),'insufficient slack')
    print('PASS',1053*(degree+1),'coefficients of degree',degree,'for regular side',*map(str,N),'and cap .978')

    return 1053*(degree+1),worst[0]
if __name__=='__main__':
    data=law.build()
    counts=0; floor=F(10)
    knots=(428,431)
    for a,b in zip(knots,knots[1:]):
        name=f'reg{a}.json'
        print(name,flush=True)
        count,worst=check(data,json.loads((HERE/name).read_text()),F(a,1000),F(b,1000))
        counts+=count;floor=min(floor,worst)
    require(counts==11583,'coefficient count')
    print('PASS',counts,'strict coefficients, minimum scaled slack times 10^12 rounded down',floor*D//1)

"""A second interval check using labelled draws and Lagrange interpolation.
Run in nearby/ using Python 3.11+. The witness data are reused.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import comb,lcm
import json,sys

BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE))
from draws import events, project, ensure, size
MULT=10**12
TOL=Q(1,10**9)

def weights(name,large,i,j):
    if name in ('coarse','fine'):
        folder=BASE/'smaller'
    else:
        folder=BASE/('terminal' if large else 'thirds')/'witnesses'
    vec=json.loads((folder/(name+'.json')).read_text())
    expected={'high':12065,'low':6039}.get(name,5503)
    ensure(len(vec)==expected and all(type(v) is int for v in vec),'witness length/type')
    off=2701*(2*j+i)
    deg=vec[off:off+2576]
    tr=vec[off+2576:off+2701]
    if name=='high':
        cap=vec[10804+i*536:11340+i*536]
        edge=vec[11876+j*88:11964+j*88]
        rect=vec[12052:]
    else:
        cap=vec[5402:5938] if name=='low' else [0]*536
        edge,rect=vec[-88:],vec[-101:-88]
    return deg,tr,cap,edge,rect

def corners(large):
    for i in range(2):
        for j in range(2):
            e=Q([2,33][i],100)
            z=Q(j,8)
            yield 'high',i,j,e,1-z,Q(9,4)*z*e
        e=Q(i,50)
        yield 'low',i,0,e,Q(122,125),Q(21,500)*e
        if large:
            e=Q([14,920][i],20000)
            yield 'res',i,0,e,1,e/10
            e=Q([11,14][i],20000)
            yield 'sub',i,0,e,1,Q(29,20000)*e
            yield 'tiny',i,0,Q(11*i,20000),1,0
        else:
            e=Q([5,46][i],1000)
            yield 'coarse',i,0,e,1,e/10
            e=Q([1,5][i],1000)
            yield 'fine',i,0,e,1,Q(11,1000)*e

def at(r,large,name,e,c,penalty,maxrect):
    q=2 if name in ('high','low') else 1
    n=q+r
    y=1/r-1 if large else r
    g=2*y**4+3*(1-2*y)**4
    target=q+(r**4*(1+g) if large else g)-penalty
    if name=='tiny':target=Q(629,500)
    # Multiply orbit slack by multiplicity times n^4 times the witness divisor.
    # Subtract 10^(-9) times that multiplier with the rectangle correction.
    return [MULT*n**4*target-TOL*(MULT*n**4+maxrect), -MULT*n**8,
            -n**4,-n**3,-n**3*(1-n),-n**2,-n**2*(1-n),-n**2*(1-n)**2,
            -c*n**2,n**4,-n**2*(n-e),n**4,target,-n**4]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def lagrange():
    # Cardinal basis at j/8 in powers of t.
    for j in range(9):
        a=[Q(1)]
        for i in range(9):
            if j==i:continue
            a=[(8*x-i*y)/(j-i) for x,y in zip([0]+a,a+[0])]
        yield a

def tables(fn):
    basis=list(lagrange())
    samples=list(zip(*(fn(Q(j,8)) for j in range(9)),strict=True))
    # Verify the reconstructed polynomial independently at a tenth node.
    t=Q(5,11)
    row=[dot(a,[t**k for k in range(9)]) for a in basis]
    ensure([dot(row,col) for col in samples]==fn(t),'degree-eight interpolation')
    for k in range(9):
        # The degree-eight Bernstein control k of t^i is C(k,i)/C(8,i).
        tf=[Q(comb(k,i),comb(8,i)) for i in range(9)]
        row=[dot(a,tf) for a in basis]
        coeff=[dot(row,col) for col in samples]
        scale=lcm(*(x.denominator for x in coeff))
        yield [int(x*scale) for x in coeff],scale

def run(data,large,lo,hi):
    num=0
    low={}
    for name,i,j,e,cost,penalty in corners(large):
        w=weights(name,large,i,j)
        orbits=list(zip(*data[:2],*project(data,w),strict=True))
        ensure(len(orbits)==size,'orbit count')
        def fn(t):return at(lo+t*(hi-lo),large,name,e,cost,penalty,max(w[-1]))
        for row,scale in tables(fn):
            for col in orbits:
                value=dot(row,col)
                ensure(value>0,(name,i,j,'coefficient'))
                margin=value*10**12//(scale*col[0]*MULT)
                if name not in low or margin<low[name]:
                    low[name]=margin
                num+=1
    ensure(num==size*9*(12 if large else 10),'wrong total')
    print('PASS',lo,hi,num,'strict coefficients')
    print('Floored scaled surplus x 10^12',sorted(low.items()))

if __name__=='__main__':
    data=events()
    run(data,True,Q(7,10)-Q(1,10**7),Q(7,10))
    run(data,False,Q(3,7),Q(3,7)+Q(1,10**6))

"""Independent replay by counting labelled draws grouped by marked-edge hits.
No imports of the other verifier or its orbit engine.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from json import loads
from draws import events, project, ensure

DEN = 10**12

def decode(name,i,j):
    path = Path(__file__).resolve().with_name('witnesses') / (name+'.json')
    w = loads(path.read_text())
    expected = 12065 if name=='high' else 6039 if name=='low' else 5503
    ensure(len(w)==expected and all(type(v)==int for v in w),'bad witness')
    q=(i+2*j)*2701
    row=w[q:q+2576], w[q+2576:q+2701]
    if name=='high':
        t=10804+536*i
        u=11876+88*j
        return *row, w[t:t+536], w[u:u+88], w[-13:]
    cap=w[5402:5938] if name=='low' else [0]*536
    return *row, cap, w[-88:], w[-101:-88]

def nodes(name):
    if name=='high':
        for i,j in product((0,1),repeat=2):
            e=F((2,33)[i],100)
            z=F(j,8)
            yield i,j,F(27,10),e,1-z,F(11283,5000)-F(9,4)*z*e
    elif name=='low':
        for i in (0,1):
            e=F(i,50)
            yield i,0,F(27,10),e,F(122,125),F(11283,5000)-F(21,500)*e
    else:
        a,b,k={'res':(14,920,F(1,10)),'sub':(11,14,F(29,20000)),'tiny':(0,11,0)}[name]
        base=F(629,500) if name=='tiny' else F(6283,5000)
        for i in (0,1):
            e=F((a,b)[i],20000)
            yield i,0,F(17,10),e,1,base-k*e

def replay(data,name):
    size,sq=data[:2]
    gaps=[]
    for i,j,n,e,c,target in nodes(name):
        weights=decode(name,i,j)
        ledger=project(data,weights)
        for m,s,terms in zip(size,sq,zip(*ledger,strict=True),strict=True):
            neutral,fa,fb,ga,gb,gc,co,ch,eo,eh,ro,rh=terms
            # All slacks are multiplied by DEN times the orbit size times n^4.
            lhs=DEN*n**4*(m*target-s*n**4)
            rhs=n**4*neutral+n**3*(fa+(1-n)*fb)
            rhs+=n**2*(ga+(1-n)*gb+(1-n)**2*gc)
            rhs+=c*n**2*co-n**4*ch
            rhs+=n**2*(n-e)*eo-n**4*eh
            rhs+=n**4*rh-target*ro
            denom=m*(DEN*n**4+max(weights[-1]))
            gap=(lhs-rhs)/denom
            ensure(gap>F(1,10**9),'insufficient margin')
            gaps.append(gap)
    ensure(len(gaps)==(4212 if name=='high' else 2106),'incomplete replay')
    print(name, len(gaps), 'strict orbit tests, floor(10^12 * score gap)', int(min(gaps)*DEN))

if __name__=='__main__':
    data=events()
    for name in ('high','low','res','sub','tiny'):
        replay(data,name)

"""Independent integer check of small instances used by shortfall-four.
No repository imports, no capped support from the next step, no moving groups,
no moment price, no earlier holes vs later holes comparison, and no pooling
between quotients. The quarter-removal inequality and crossing estimates are
mathematical inputs. Triples printed are (degree, remainder, residual quotient).
Run with python3 -IB small_cases.py.
"""
if not __debug__: raise RuntimeError('Assertions must be enabled')
from functools import cache

def F(n,d):
    return n//d*d**4 + F(d,n%d) if d else 0

def setup(d,m):
    D=m*d**3-F(d,m)
    R=F(d,m)-m**4
    H=m*(d-m)
    return D,R,H

@cache
def prior(d,e):
    assert 2<=4*e<=d*d
    def gain(a,b):
        G=min(d-max(b,(e-1)//d+1),e+1-a)
        return max((2*d-3*a)*g - 2*a*max(0,g-b) for g in range(1,G+1))
    return e*max(-4*d*d+6*e+4*d*(a+b)-7*a*b+gain(a,b)+gain(b,a)
                  for a in range(1,d) for b in range(1,d) if a+b<=e+1)
def L(d,e,h):
    assert 2<=4*e<=d*d, (d,e,h)
    return min(2*(d*d-e)*h, (2*d*d+4*e)*e*h//(d*d))

@cache
def last(d,m,e,h,f):
    def gain(a,b):
        G=min(d-max(b,(e-1)//d+1),d-m+f,e+1-a)
        return max([-(10**20)]+[2*(d-a)*g-2*a*max(0,g-b)+min(a,m)*(2*min(m,d-g)+g)
                   for g in range(1,G+1)])
    def corner(i,j):
        return max(2*d*(a+b)-4*a*b+min(a*b,e)+i*gain(a,b)+j*gain(b,a)-4*i*j*a*b
              for a in range(1,d+1) for b in range(1,d+1) if a+b<=e+1)
    A,B,C=corner(0,0),corner(1,0),corner(1,1)
    return -4*d*d*e+2*e*e+(e+h)**2+max((z-2*h)*A+2*(e+h-z)*B+z*C for z in (max(0,2*h),e+h))//2
def check(d,m,q):
    D,R,H=setup(d,m)
    def us(k,c,S):
        assert c<(k*d+m)*d
        n=k*d+m
        emax=(D+S-d*d*c)//(n*d-c)
        assert 4*emax<=d*d,(d,m,q,k,c,S,emax)
        return range(2,emax+1)
    states={e:min(prior(d,e),L(d,e,e)) for e in us(q,0,0)}
    for k in range(q-1,1,-1):
        t={}
        for c,S in states.items():
            for e in us(k,c,S):
                for h in range(max(-e,e-2*c),e+1):
                    t[c+h]=max(t.get(c+h,-10**12), S+L(d,e,h))
        states=t
    best=None
    for c,S in states.items():
        for e in us(1,c,S):
            for h in range(max(-e,e-2*c,H-c),min(e,H+m*m-c)+1):
                f=c+h-H
                P=max(f*(2*m*m-f),f*(4*m*m-2*m*(f+1)+f))
                gap=S+min(L(d,e,h),last(d,m,e,h,f))-P-R
                best=max(best or (gap,c,S,e,h,f),(gap,c,S,e,h,f))
    return None if best is None else best[0]

expected={(4,2,2):-48,(4,3,2):-49,(5,1,2):None,
          (6,2,2):-148,(6,2,3):-167,(6,2,4):None,(6,2,5):None,
          (5,4,2):-103,(6,4,2):-60,(7,4,2):-36}
results={}
for d,m in [(3,1),(4,1),(4,2),(4,3),(5,1),(6,2),(5,4),(6,4),(7,4)]:
    D,R,H=setup(d,m)
    # The first kernel requires 2(qd+m)d <= D. Remainder 4 is used
    # only for inner degree d on side 2d+4, hence q<=2 there.
    cap=(D//(2*d)-m)//d
    if m==4: cap=min(2,cap)
    if cap<2: print((d,m),'excluded by initial kernel alone')
    for q in range(2,cap+1):
        ans=check(d,m,q)
        results[d,m,q]=ans
        print((d,m,q),ans if ans is not None else 'infeasible')
        assert ans is None or ans<0
assert results==expected

"""Exact audit of the small stability comparison. Run with Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import Counter
if not __debug__:
    raise RuntimeError("Run without -O (checks use assert)")

def scalars():
    v,V = Q('.691'),Q('.7')
    y,Y = Q(3,7),Q('.4472')
    assert y == 1/V-1 and 1/v-1 <= Y and 2 < 1/Y <= 1/y <= 2+Q(1,3)
    assert not any(y<=Q(a,d)<=Y for d in range(1,7) for a in range(d+1))
    target = Q('.101')*Q('.00055')/v**4
    assert 4*target < Q('.0011')
    u = Q('.022')
    assert u < Q(1,8) and (2+4*u)*u < Q('.05')
    # P18's low-low corners give a loss at most 4u^2 below 2-4u.
    for a,b in product([0,u],repeat=2):
        L = 2-8*u+5*a*b + 2*(1-2*a)*max(b,u)+2*(1-2*b)*max(a,u)
        assert L >= 2-4*u-4*u**2
    h=Q('.0091')
    t=Q('.0045')
    assert h*(1-h)>2*t and h+Q(1,7)<Q(1,4)
    z=Q('.419')
    assert y-h>z
    W,G=Q('.791'),Q('.90')
    assert W>=1-z/2 and 1-W>0>1-W-z/2
    assert Y+W*(1-Y)<=Q('.89')
    assert all(Q('.89')-r*(Q('.89')-r)/2<=Q('.8') for r in [z,Y])
    assert W<=Q('.8') and Q('1.11')*W<=G
    assert G-Q('.8')==Q('.1')
    assert 5+2*W/Q('.1')<25
    assert G-W==Q('.109')
    assert 1/(G-W)+1/W<Q('10.45')
    assert 5+W*Q('10.45')+1/(G-W)<25
    assert 2-Y-Y**2-G >= Q('.452')
    assert (Q('.452')-25*t)*Q('.001')>target
    assert Q('.452')-25*Q('.001')==Q('.427')
    assert Q('.427')*v**2>2*Q('.101')
    print("All scalar comparisons pass by rational arithmetic.")

def T(rows):
    return sum((i&j).bit_count()**2 for i in rows for j in rows)

def cols(rows,n):
    return [sum((row>>j)&1 for row in rows) for j in range(n)]

def repair(D,d,stats):
    n=len(D)
    s=n-d
    Qmat=[((1<<n)-1)^row for row in D]
    x=[row.bit_count()-s for row in Qmat]
    y=[col-s for col in cols(Qmat,n)]
    if min(x+y)<0:
        return
    stats['tested']+=1
    P=sum(a*a for a in x+y)
    t=sum(x)
    U=sum(a*b for i,a in enumerate(x) for j,b in enumerate(y) if Qmat[i]>>j&1)
    TD,TQ=T(D),T(Qmat)
    assert TD==d**4-s**4+TQ-4*(d*d-s*d+s*s)*t+2*(d-s)*P+2*t*t-4*U
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            if x[i] and y[j] and Qmat[i]>>j&1:
                Qmat[i]^=1<<j
                x[i]-=1
                y[j]-=1
                stats['direct']+=1
    while any(x):
        i=next(i for i,a in enumerate(x) if a)
        j=next(j for j,b in enumerate(y) if b)
        k=next(k for k,row in enumerate(Qmat) if row>>j&1)
        l=next(l for l in range(n) if (Qmat[i]&~Qmat[k])>>l&1)
        assert not x[k] and not y[l]
        Qmat[k]^=(1<<l)|(1<<j)
        Qmat[i]^=1<<l
        x[i]-=1
        y[j]-=1
        stats['indirect']+=1
    assert all(r.bit_count()==s for r in Qmat) and all(c==s for c in cols(Qmat,n))
    assert TQ-T(Qmat)<=8*s*s*t+4*t*t+4*U
    repaired=[((1<<n)-1)^r for r in Qmat]
    assert T(repaired)-TD>=4*(d*d-d*s-s*s)*t-2*(d-s)*P-6*t*t

def finite():
    stats=Counter()
    for n in range(1,5):
        for D in product(range(1<<n),repeat=n):
            for d in range(1,n+1):
                repair(D,d,stats)
    print("Individual binary diagonals, side 1-4, every eligible degree:",dict(stats))
    stats=Counter()
    for n in range(2,6):
        for d in range(1,n//2+1):
            bits=[sum(1<<j for j in C) for C in combinations(range(n),d)]
            for A in product(bits,repeat=n):
                if any(u!=d for u in cols(A,n)):
                    continue
                stats['regular']+=1
                TA=T(A)
                for m in range(d,n-d+1):
                    stats['cuts']+=1
                    mask=(1<<m)-1
                    B,X=[i&mask for i in A[:m]],[i>>m for i in A[:m]]
                    Y,D=[i&mask for i in A[m:]],[i>>m for i in A[m:]]
                    a,g=[i.bit_count() for i in X],cols(X,n-m)
                    f,b=[i.bit_count() for i in Y],cols(Y,m)
                    r=n-m-d
                    t=sum(a)
                    assert sum(g)==sum(f)==sum(b)==t
                    P=sum(u*u for u in a+b+f+g)
                    correction=sum(u*max(0,u-r) for u in a+b)
                    assert TA-T(B)-T(D)<=2*d*P-2*r*correction+4*t*t
    print("All labeled regular matrices through side 5 with 2d<=n, all cut sizes:",dict(stats))
    print("Diagonal identity, two-stage repair, gain, and sharper crossing bounds pass.")
if __name__=="__main__":
    scalars()
    finite()

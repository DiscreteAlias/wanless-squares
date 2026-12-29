"""Check event identities on distributions from actual graphs. Python 3.11+."""
from collections import Counter
from itertools import product, combinations_with_replacement
from math import factorial, prod
from draws import events,ensure,orbit,size

def euclid(n,d):
    if not d:
        return [(0,)*n]*n
    if n==d:
        return [(1,)*n]*n
    if n>=2*d:
        return [(1,)*d+(0,)*(n-d)]*d+[(0,)*d+r for r in euclid(n-d,d)]
    return [tuple(1-v for v in row) for row in euclid(n,n-d)]

def frequencies(M):
    # Sum over ordered row samples, compressing repeated neighborhoods as types.
    # For fixed ordered row samples, columns are independent. Count their
    # unordered samples and restore permutations by the multinomial coefficient.
    count = [0]*size
    for A in (M,list(zip(*M))):
        src = Counter(A)
        hist = Counter()
        for rows in product(src,repeat=4):
            cols = tuple(sorted(sum(bit<<j for j,bit in enumerate(v)) for v in zip(*rows)))
            hist[cols] += prod(src[r] for r in rows)
        for cols,weight in hist.items():
            dist = Counter(cols)
            for t in combinations_with_replacement(dist,5):
                multi = Counter(t)
                ways = factorial(5)//prod(factorial(c) for c in multi.values())
                count[orbit(t)] += weight*ways*prod(dist[v] for v in t)
    ensure(sum(count)==2*len(M)**9,'probability total')
    return count

def check(data,A,d):
    n = len(A)
    ensure(max(map(sum,A))<=d and max(map(sum,zip(*A)))<=d,'degree cap')
    mass,rect,Aevents,Pevents,caps,edges,squares = data
    tallies = frequencies(A)
    ensure(all(f%r==0 for f,r in zip(tallies,mass)),'nonuniform orbit')
    mu = [f//r for f,r in zip(tallies,mass)]
    def mean(v):
        return sum(mu[i]*j for i,j in v.items())
    m = sum(map(sum,A))
    common = [[sum(x*y for x,y in zip(row,s)) for s in A] for row in A]
    K = max(sum(row[i]*col[i] for i in range(n)) for row in common for col in zip(*A))
    T = sum(sum(x*x for x in row) for row in common)
    ensure(sum(a*b for a,b in zip(mu,rect))==2*n**5*T,'square expectation')
    stats=[]
    def signs(vals,ident=False):
        ensure(min(vals)>=0 and (not ident or max(vals)==0),'event violation')
        stats.append(sum(v>0 for v in vals))
    signs([sum(mean(row)*d**(len(E)-1-h)*(d-n)**h for h,row in enumerate(E))
           for E in Aevents])
    signs([mean(v) for v in Pevents],True)
    signs([K*mean(base)-n**2*mean(mark) for base,mark in caps])
    signs([m*mean(base)-n**2*mean(mark) for base,mark in edges],True)
    signs([n**4*mean(mark)-T*mean(base) for base,mark in squares],True)
    ensure(stats[0]==0 if m==d*n else stats[0]>0,'degree equality missing')
    print('n d m trace max_kernel occupied_orbits positive_degree positive_cap',n,d,m,T,K,
          sum(c>0 for c in mu),stats[0],stats[2],flush=True)

if __name__=='__main__':
    data=events()
    for d,lines in [(3,['1110','1001','1000','0000']), (2,['100','011','010']),
                    (3,['11100','01110','01001','10010','10100'])]:
        check(data,[tuple(map(int,r)) for r in lines],d)
    for n,d in [(10,3),(17,7),(27,10)]:
        check(data,euclid(n,d),d)
    print('PASS 6 graph laws and',size,'orbits,',6*3338,'event tests')

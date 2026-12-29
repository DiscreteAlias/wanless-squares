"""Finite controls for the adjacent-block proof and the open connected comparison."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from component_deficit import check, components, exhaust, ring

if not __debug__:
    raise RuntimeError("Enable assertions")


def price(d):
    return comb(d,2)**2-(d-1)**2


def euclid(n,d):
    if not d:
        return 0
    q,r = divmod(n,d)
    return q*d**4+euclid(d,r)


def insert(rows,d,i,j):
    # Use fresh high bits for the block, with its low corner missing.
    assert rows[i] & (1<<j)
    n = len(rows)
    full = ((1<<d)-1)<<n
    new = list(rows)+[full]*d
    new[i] ^= (1<<j)|(1<<n)
    new[n] ^= (1<<j)|(1<<n)
    return new


def blocks(rows,d):
    for ids in combinations(range(len(rows)),d):
        counts = Counter(rows[i] for i in ids)
        if len(counts)!=2:
            continue
        (base,x),(last,y) = counts.most_common()
        if x!=d-1 or (last & base).bit_count()!=d-1:
            continue
        i, = (r for r in ids if rows[r]==last)
        yield set(ids),base,i,base & ~last,last & ~base


def bypass(rows,d,first,second):
    # Remove second and give the outgoing edge of first a new target.
    _,_,i,_,_ = first
    omit,cols,_,_,dst = second
    assert not (rows[i] & dst)
    keep = [j for j in range(len(rows)) if not cols & (1<<j)]
    new = []
    for r,row in enumerate(rows):
        if r in omit:
            continue
        if r==i:
            row |= dst
        new.append(sum(((row>>j)&1)<<k for k,j in enumerate(keep)))
    return check(new,d)


def audit(rows,d,k,squares):
    n = len(rows)
    if 2*d<=n:
        ref = (euclid(n,d)-n*d*(2*d-1))//4
        # A finite test of the question at the end of the note.
        if k==1:
            assert ref-squares>=(n//d-1)*(d-1)**2
    if d<3:
        return
    b = sum(len(part) for part in components(rows) if len(part)>d)
    deficit = n*d**3-4*squares-n*d*(2*d-1)
    parts = list(blocks(rows,d)) if b>=2*d else []
    pairs = 0
    for p in parts:
        for t in parts:
            if p is t:
                continue
            assert not p[0]&t[0] and not p[1]&t[1]
            if p[4]!=t[3]:
                continue
            pairs += 1
            newk,newscore,_ = bypass(rows,d,p,t)
            assert newk==k
            assert squares-newscore==price(d)-int(t[4]==p[3])*(d-1)**2
    if not pairs:
        assert deficit>=(4*d-6)*b


def extremal_controls():
    tests = 0
    for d in range(3,13):
        for q in range(2,9):
            for k in range(1,q):
                rows = ring(d,q,k)
                _,s,_ = check(rows,d)
                # The first two blocks are explicitly known, even for a 2-cycle.
                bits = (1<<d)-1

                def block(t):
                    return set(range(t*d,t*d+d)),bits<<(t*d),t*d,1<<(t*d),1<<(((t+1)%(q-k+1))*d)

                p,t = block(0),block(1)
                newk,s2,_ = bypass(rows,d,p,t)
                assert newk==k and s-s2==price(d)-(d-1)**2*int(q-k==1)
                newk,s3,_ = check(insert(rows,d,0,d),d)
                assert newk==k and s3-s==price(d)
                tests += 1
        full = [(1<<d)-1]*d
        assert check(insert(full,d,0,0),d)[1]==2*price(d)
    return tests


def endpoint():
    total = 0
    for d in range(2,21):
        for q in range(2,13):
            n = (q+1)*d-1
            v = (q-1)*d
            rows = [((1<<d)-1)<<(d*i) for i in range(q-1) for _ in range(d)]
            rows += [(1<<(v+i))|(((1<<(d-1))-1)<<(v+d)) for i in range(d)]
            rows += [((1<<d)-1)<<v]*(d-1)
            c,s,_ = check(rows,d)
            assert c==q and 4*s+n*d*(2*d-1)==euclid(n,d)
            for i in range(q):
                rows[i*d] ^= (1<<(i*d))|(1<<(((i+1)%q)*d))
            c,connected,_ = check(rows,d)
            assert c==1 and s-connected==(q-1)*(d-1)**2
            total += 1
    return total


if __name__=='__main__':
    # Sides through eight include both orientations of the two-block exception.
    count = sum(exhaust(n,d,audit)[0] for n in range(2,9) for d in range(2,n+1))
    assert count==13675
    print('PASS',count,'ordered representatives, adjacency bound and bypasses')
    assert extremal_controls()==280
    print('PASS 280 pairs of bypass and insertion checks, plus insertions at full blocks')
    assert endpoint()==209
    print('PASS 209 constructions at remainder d-1')

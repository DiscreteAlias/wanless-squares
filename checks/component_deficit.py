"""Direct square counts and component checks for the common-neighbor bound."""
from collections import Counter
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def components(rows):
    left = list(rows)
    while left:
        cols = left[0]
        old = 0
        while cols != old:
            old = cols
            for row in left:
                if row & cols:
                    cols |= row
        block = [row for row in left if row & cols]
        left = [row for row in left if not row & cols]
        assert len(block)==cols.bit_count()
        yield block


def is_cycle_of_blocks(block, d):
    # Find disjoint d by d squares with one hole each, then test the wiring.
    if len(block)%d:
        return False
    groups = Counter(block)
    bases = [row for row in groups if groups[row]==d-1]
    extra = [row for row in groups if groups[row]==1]
    if len(bases)*d!=len(block) or len(extra)!=len(bases):
        return False
    used = 0
    links = {}
    for base in bases:
        if used & base:
            return False
        used |= base
        candidates = [row for row in extra if (row & base).bit_count()==d-1]
        if len(candidates)!=1:
            return False
        row, = candidates
        extra.remove(row)
        links[base & ~row] = row & ~base
    if set(links)!=set(links.values()) or len(links)!=len(bases):
        return False
    x = next(iter(links))
    seen = set()
    while x not in seen:
        seen.add(x)
        x = links[x]
    return len(seen)==len(bases)


def check(rows, d):
    n = len(rows)
    assert all(x.bit_count()==d and 0<=x<1<<n for x in rows)
    assert all(sum((x>>j)&1 for x in rows)==d for j in range(n))
    count = sum(comb((x&y).bit_count(),2) for j,x in enumerate(rows) for y in rows[:j])
    deficit = n*d**3 - n*d*(2*d-1) - 4*count
    parts = list(components(rows))
    other = [part for part in parts if len(part)>d]
    b = sum(map(len,other))
    equal = d==2 or all(is_cycle_of_blocks(part,d) for part in other)
    assert deficit*d >= 4*b*(d-1)**2
    assert (deficit*d == 4*b*(d-1)**2)==equal
    if n%d==0 and len(parts)<n//d:
        target = 4*(n//d-len(parts)+1)*(d-1)**2
        assert deficit>=target
        assert (deficit==target)==(equal and len(other)==1)
    return len(parts),count,equal


def exhaust(n, d, audit=None):
    # A lexicographically least sequence of row masks is sorted. Two columns
    # still equal on its prefix must receive a new 1 in the lower bit first.
    masks = [x for x in range(1<<n) if x.bit_count()==d]
    need = [d]*n
    rows = []
    stats = Counter()
    peaks = {}

    def visit(first, tied):
        left = n-len(rows)
        if not left:
            k,squares,equal = check(rows,d)
            if audit is not None:
                audit(rows,d,k,squares)
            stats[equal] += 1
            peaks[k] = max(peaks.get(k,-1),squares)
            return
        must = sum(1<<j for j,v in enumerate(need) if v==left)
        full = sum(1<<j for j,v in enumerate(need) if v==0)
        for i in range(first,len(masks)):
            x = masks[i]
            if x&full or x&must!=must or (x>>1)&~x&tied:
                continue
            rows.append(x)
            for j in range(n):
                need[j] -= (x>>j)&1
            visit(i,tied & ~(x^(x>>1)))
            for j in range(n):
                need[j] += (x>>j)&1
            rows.pop()

    visit(0,(1<<(n-1))-1)
    assert stats.total()>0
    if n%d==0:
        q = n//d
        assert set(peaks)==set(range(1,q+1))
        for k,score in peaks.items():
            assert score==q*comb(d,2)**2-(0 if k==q else (q-k+1)*(d-1)**2)
    return stats.total(),stats[True]


def ring(d, q, k):
    rows = [((1<<d)-1) << (i*d) for i in range(q) for _ in range(d)]
    for i in range(q-k+1):
        j = (i+1)%(q-k+1)
        rows[i*d] ^= (1<<(i*d)) | (1<<(j*d))
    return rows


def scalars():
    # Tangents to the two concave upper bounds on the normalized deficit.
    for t,hi in [(Q('.636'),Q(2,3)), (Q('.68'),Q(1))]:
        if hi<1:
            value = t-t**4-(1-t)**4-(2*t-1)**4
            slope = 1-4*t**3+4*(1-t)**3-8*(2*t-1)**3
        else:
            value = t-t**4-2*(1-t)**4
            slope = 1-4*t**3+8*(1-t)**3
        assert slope>0 and value+slope*(hi-t)<Q(9,20)
    assert Q(9,80)*(Q(5,4)**2)<Q(1,5)
    assert Q(4,5)**2-Q(9,80)*5>Q('1e-9')
    assert Q('2.5e-10')*5>Q('1e-9')


if __name__=='__main__':
    scalars()
    print('PASS two tangents and the paired-interval constants')
    sizes = total = equalities = 0
    for n in range(2,10):
        cases = ties = 0
        for d in range(2,n+1):
            c,t = exhaust(n,d)
            sizes += 1
            cases += c
            ties += t
        total += cases
        equalities += ties
        print('PASS side',n,'representatives',cases,'equalities',ties,flush=True)
    builds = 0
    for d in range(2,13):
        for q in range(2,10):
            for k in range(1,q):
                parts,score,eq = check(ring(d,q,k),d)
                assert eq and parts==k
                assert score==q*comb(d,2)**2-(q-k+1)*(d-1)**2
                builds += 1
    assert (sizes,total,equalities,builds)==(36,1016302,909,396)
    print('PASS',sizes,'size pairs and',builds,'constructions')

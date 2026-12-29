"""Direct binary construction and four-cycle counts in ordinary vertex units."""
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def build(n, d):
    if d == 0:
        return [0]*n
    if n < 2*d:
        return [((1 << n)-1) ^ row for row in build(n,n-d)]
    return [(1 << d)-1]*d + [row << d for row in build(n-d,d)]


def audit(n, d, trace):
    rows = build(n,d)
    assert len(rows) == n and max(rows) < (1 << n)
    assert all(row.bit_count() == d for row in rows)
    assert all(sum((row >> j) & 1 for row in rows) == d for j in range(n))
    assert sum((a & b).bit_count()**2 for a in rows for b in rows) == trace
    cycles = sum(comb((a & b).bit_count(),2) for i,a in enumerate(rows) for b in rows[:i])
    assert 4*cycles+n*d*(2*d-1) == trace
    sizes = []
    seen = 0
    for subset in rows:
        if subset & seen:
            continue
        old = 0
        while old != subset:
            old = subset
            for row in rows:
                if old & row:
                    subset |= row
        assert not (subset & seen)
        seen |= subset
        sizes.append(subset.bit_count())
    assert sizes == [d]*(n//d-1)+[d+n%d]
    return cycles


for d,r,add,first in [(3,2,18,15), (8,3,180,1523), (11,8,4276,6657)]:
    results = [audit((q*d+r)*t,d*t,(q*d**4+add)*t**4)
               for q in range(2,11) for t in range(1,6)]
    assert results[0] == first and len(results) == 45
    print("PASS", r, "over", d, len(results), "examples, first count", first)

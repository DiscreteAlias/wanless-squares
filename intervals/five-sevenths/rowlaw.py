"""Four-by-five orbit sums from multisets of four five-bit rows.

Pure Python 3.11+. The old event numbering is shared with the witnesses.
No orbit table, generator or other checker is imported.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement as multisets, permutations
from math import comb, factorial, prod


def require(ok, message):
    if not ok:
        raise ValueError(message)


def bit_map(order):
    return tuple(sum(((x >> src) & 1) << dst for dst, src in enumerate(order))
                 for x in range(1 << len(order)))


# The old events are indexed by column words. Close sorted column lists
# under adjacent row swaps to recover this ordering.
SWAPS = tuple(bit_map(o) for o in ((1,0,2,3), (0,2,1,3), (0,1,3,2)))


def rep_table(n):
    table = {}
    for pat in multisets(range(16), n):
        if pat in table:
            continue
        table[pat] = pat
        q = [pat]
        for a in q:
            for f in SWAPS:
                b = tuple(sorted(f[x] for x in a))
                if b not in table:
                    table[b] = pat
                    q.append(b)
                else:
                    require(table[b] == pat, "colliding pattern orbits")
    return table


def rows(pat, nr):
    return tuple(sum(((v >> i) & 1) << j for j, v in enumerate(pat))
                 for i in range(nr))


def catalogue():
    small = {k:rep_table(k) for k in (3,4,5)}
    def patterns(k, m=4):
        return sorted(p for p,t in small[k].items() if p==t and p[-1] < 2**m)

    # Marks use zero-based row (or column) numbers.
    number = 0
    marked = {k:defaultdict(list) for k in (3,4)}
    for k in (4,3):
        for t in patterns(k):
            group = []
            for perm in permutations(range(4)):
                act = bit_map(perm)
                if sorted(act[v] for v in t) == list(t):
                    group.append(perm)
            for marks in multisets(range(4), 5-k):
                if marks == min(tuple(sorted(g[j] for j in marks)) for g in group):
                    marked[k][rows(t,4)].append((number, *marks))
                    number += 1
    fresh_row = defaultdict(list)
    for t in patterns(5,3):
        for j in range(5):
            if not j or t[j-1] != t[j]:
                fresh_row[rows(t,3)].append((number,j))
                number += 1

    # Marked first row and first column. Swap the other two old rows.
    mixed = {}
    flip = bit_map((0,2,1))
    for a in range(8):
        for rest in multisets(range(8), 3):
            t = (a,)+rest
            if t <= (flip[a],)+tuple(sorted(flip[v] for v in rest)):
                mixed[rows(t,3)] = (number, len(mixed))
                number += 1
    require(number == 2576 and len(mixed)==536, "degree or kernel count")
    tr = {}
    for t in patterns(4):
        mate = small[4][tuple(sorted(rows(t,4)))]
        if t < mate:
            tr[rows(t,4)] = (number,1)
            tr[rows(mate,4)] = (number,-1)
            number += 1
    require(number == 2701 and len(tr)==250, "transpose count")
    edge = {rows(t,3):i for i,t in enumerate(patterns(4,3),start=1)}
    rect = {rows(t,2):i for i,t in enumerate(patterns(3,2))}
    require(len(edge)==87 and len(rect)==13, "edge or rectangle count")
    return marked[4], marked[3], fresh_row, mixed, tr, edge, rect


def row_families():
    # This enumeration is independent of the old-event keys. An orbit
    # consists of all column images with all distinct row orderings.
    columns = tuple(bit_map(g) for g in permutations(range(5)))
    seen = set()
    for family in multisets(range(32),4):
        if family in seen:
            continue
        images = {tuple(sorted(g[x] for x in family)) for g in columns}
        require(seen.isdisjoint(images), "overlapping row families")
        seen.update(images)
        stabilizer = sum(tuple(sorted(g[x] for x in family))==family for g in columns)
        repeat = prod(factorial(k) for k in Counter(family).values())
        expected = factorial(4)*factorial(5)//(stabilizer*repeat)
        yield images, expected
    require(len(seen)==comb(35,4), "missing row family")


@cache
def inventory():
    single, pair, rowmark, mixed, trans, edge, rect = catalogue()
    out = []
    for images, expected in row_families():
        # d2,d3,d4 are coefficients of N^2,N^3,N^4 in N^4 times the
        # degree and transpose terms. For the last three event types
        # 'o' counts old events and 'h' those also containing all marks.
        d2,d3,d4,ko,kh,eo,eh,ro,rh = (Counter() for _ in range(9))
        m = sq = 0
        for family in images:
            for r in set(permutations(family)):
                m += 1
                a,b,c,d = r
                sq += (a & b & 3) == 3
                old = a&15,b&15,c&15,d&15
                for i,j in single.get(old,()):
                    d3[i] += 1
                    if r[j] & 16:
                        d4[i] -= 1
                if old in trans:
                    i,sign = trans[old]
                    d4[i] += sign
                for i,j,k in pair.get((a&7,b&7,c&7,d&7),()):
                    u,v = r[j]>>3 & 1, r[k]>>4
                    d2[i] += 1
                    d3[i] -= u+v
                    d4[i] += u*v
                for i,j in rowmark.get((a,b,c),()):
                    d3[i] += 1
                    d4[i] -= d>>j & 1
                mark = old[:3]
                if mark in mixed:
                    i,k = mixed[mark]
                    u,v = d & 1, a>>4
                    d2[i] += 1
                    d3[i] -= u+v
                    d4[i] += u*v
                    ko[k] += 1
                    kh[k] += u*v*(d>>4)
                eo[0] += 1
                eh[0] += d>>4
                if mark in edge:
                    i = edge[mark]
                    eo[i] += 1
                    eh[i] += d>>4
                j = rect.get((a&7,b&7))
                if j is not None:
                    ro[j] += 1
                    rh[j] += (c & d & 24)==24
        require(m==expected, "orbit-stabilizer mass")
        sparse = tuple(tuple((j,c) for j,c in stat.items() if c)
                       for stat in (d2,d3,d4,ko,kh,eo,eh,ro,rh))
        out.append((m,sq,*sparse))
    require((len(out),sum(r[0] for r in out),sum(r[1] for r in out))
            == (1053,2**20,2**16), "array count")
    totals(out)
    return out


def totals(out):
    # Summing each event over all labels gives iid fair bits.
    stats = [Counter() for _ in range(9)]
    for orbit in out:
        for acc, terms in zip(stats, orbit[2:], strict=True):
            for j,c in terms:
                acc[j] += c
    q,l,u,ko,kh,eo,eh,ro,rh = stats
    for j in range(2701):
        t = q[j],l[j],u[j]
        if j < 2576:
            require(t in ((0,16,-8), (256,-256,64), (0,32,-16)),
                    ("degree total", j, t))
        else:
            require(t == (0,0,0), "transpose total")
    for j in range(536):
        require((ko[j],kh[j])==(256,32), "kernel total")
    for j in range(88):
        require(eo[j]==2*eh[j]==(2**20 if j==0 else 256), "edge total")
    for j in range(13):
        require((ro[j],rh[j])==(2**14,2**10), "rectangle total")


def project(weights, orbit):
    """Map weights to the nine integer sums for a single orbit."""
    deg,cap,edge,rect = weights
    terms = deg,deg,deg,cap,cap,edge,edge,rect,rect
    return tuple(sum(w[k]*v for k,v in stat)
                 for w,stat in zip(terms, orbit[2:], strict=True))


if __name__=="__main__":
    data = inventory()
    print("PASS",len(data),"orbits,",sum(r[0] for r in data),
          "arrays, all orbit sizes and 3338 event totals")

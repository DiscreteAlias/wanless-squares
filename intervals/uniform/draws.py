"""Labelled samples grouped by the number of present marked edges.

Uses the V19 ordering of rows. Build all coefficients here from tuples of
allowed columns. No certificate or precomputed orbit table is imported.
"""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement as multi, permutations, product
from math import factorial, prod

def ensure(condition, detail):
    if not condition:
        raise ValueError(detail)

bits = (1, 2, 4, 8)
allcol = range(16)
renamings = [tuple(sum(replacement for bit, replacement in zip(bits, order)
                        if v & bit) for v in allcol)
             for order in permutations(bits)]

@cache
def least(ordered):
    return min(tuple(sorted(g[x] for x in ordered)) for g in renamings)

@cache
def types(n):
    return tuple(t for t in multi(allcol, n) if t == least(t))

labels = {t:k for k, t in enumerate(types(5))}
size = len(labels)
ensure(size == 1053, 'orbit count')

def orbit(t):
    return labels[least(tuple(sorted(t)))]

def count(prefix=(), others=()):
    return Counter(orbit(prefix+suffix) for suffix in product(*others))

def hit_table(columns, old=(), marks=()):
    # A tuple of k marked entries contributes p^(k-h) (p-1)^h precisely
    # when h marked entries are present. Store orbit frequencies by h.
    table = [Counter() for _ in range(len(marks)+1)]
    for tail in product(*columns):
        h = sum(bool(tail[i] & mark) for i, mark in marks)
        table[h][orbit(old+tail)] += 1
    return table

def pair(columns, marks):
    old = Counter()
    hit = Counter()
    for draw in product(*columns):
        i = orbit(draw)
        old[i] += 1
        if all(draw[j] & bit == bit for j, bit in marks):
            hit[i] += 1
    return old, hit

def complete(t, extra):
    return tuple(tuple(a+b for b in extra) for a in t)

def events():
    # Check the normalization of every orbit by a second, stabilizer count.
    full = count(others=(allcol,)*5)
    mass = [full[i] for i in range(size)]
    for t, i in labels.items():
        stab = sum(tuple(sorted(g[v] for v in t)) == t for g in renamings)
        mult = prod(factorial(m) for m in Counter(t).values())
        ensure(mass[i]*stab*mult == factorial(4)*factorial(5), 'orbit mass')
    both = tuple(j for j in allcol if j & 3 == 3)
    squares = count(others=(both, both)+(allcol,)*3)
    square = [squares[i] for i in range(size)]
    ensure(sum(mass) == 2**20 and sum(square) == 2**16, 'sample mass')
    A, P, cap, edge, rect = [], [], [], [], []
    # The transpose of an exact 4 by 4 pattern also has a free fifth column.
    for t in types(4):
        trans = tuple(sum(1 << j for j,v in enumerate(t) if v & b) for b in bits)
        u = least(tuple(sorted(trans)))
        if t < u:
            v = count(t, (allcol,))
            v.subtract(count(u, (allcol,)))
            P.append(v)
    # Fresh columns, using a marked old row for each missing degree.
    for k in (1, 2):
        for t in types(5-k):
            seen = set()
            for marks in multi(bits, k):
                key = min((tuple(sorted(g[v] for v in t)),
                           tuple(sorted(g[v] for v in marks))) for g in renamings)
                if key in seen:
                    continue
                seen.add(key)
                A.append(hit_table((allcol,)*k, t, tuple(enumerate(marks))))
    # Fresh fourth row on a 3 by 5 event.
    for t in types(5):
        if max(t) < 8:
            for value in sorted(set(t)):
                A.append(hit_table(complete(t, (0,8)), marks=((t.index(value),8),)))
    # Fresh row and column on an event marking the first row and column.
    swap = (0,1,4,5,2,3,6,7)
    for a in range(8):
        for tail in multi(range(8),3):
            if (a,tail) > (swap[a],tuple(sorted(swap[x] for x in tail))):
                continue
            cols = complete((a,)+tail, (0,8))+(allcol,)
            A.append(hit_table(cols, marks=((0,8),(4,1))))
            cap.append(pair(cols, ((0,8),(4,9))))
    # The unconditional edge and then edges independent of a 3 by 4 event.
    edge.append(pair((allcol,)*5, ((4,8),)))
    for t in types(4):
        if max(t) < 8:
            edge.append(pair(complete(t,(0,8))+(allcol,), ((4,8),)))
    # The last two rows and columns are fresh, independent of the 2 by 3 event.
    for t in types(3):
        if max(t) < 4:
            rect.append(pair(complete(t,(0,4,8,12))+(allcol,)*2, ((3,12),(4,12))))
    ensure(tuple(map(len,(A,P,cap,edge,rect)))==(2576,125,536,88,13), 'event counts')
    for old, hit in cap:
        ensure((sum(old.values()),sum(hit.values()))==(256,32),'cap mass')
    for old, hit in edge:
        ensure(sum(old.values())==2*sum(hit.values()),'edge mass')
    for old, hit in rect:
        ensure(sum(old.values())==16*sum(hit.values()),'rectangle mass')
    print('PASS 2^20 draws, 1053 orbit sizes, 2576 degree, 125 transpose,',
          '536 cap, 88 edge, 13 rectangle events', flush=True)
    return mass, square, A, P, cap, edge, rect

def project(data, weights):
    # Keep six components for the degree/transpose terms:
    # 1, p, p-1, p^2, p(p-1), (p-1)^2.
    mass, square, A, P, cap, edge, rect = data
    deg, equality, cap_w, edge_w, rect_w = weights
    ensure(all(v >= 0 for group in (deg,cap_w,rect_w) for v in group), 'negative weight')
    out = [[0]*size for _ in range(12)]
    def add(index, value, vec):
        if value:
            dest = out[index]
            for i, n in vec.items():
                dest[i] += value*n
    for w, row in zip(equality, P, strict=True):
        add(0, w, row)
    for w, row in zip(deg, A, strict=True):
        for h, component in enumerate(row):
            add((1 if len(row)==2 else 3)+h,w,component)
    for start, raw, group in ((6,cap,cap_w),(8,edge,edge_w),(10,rect,rect_w)):
        for w, (old,hit) in zip(group,raw,strict=True):
            add(start,w,old)
            add(start+1,w,hit)
    return out

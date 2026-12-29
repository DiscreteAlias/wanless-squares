"""Independent event enumeration and power conversion, adapted from the B22 labelled audit."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement as multisets
from itertools import permutations, product
import json
from math import comb, factorial, lcm, prod
from pathlib import Path

D = 10**12
M = 1053
def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    def distinct(pairs):
        vals = dict(pairs)
        require(len(vals) == len(pairs), 'repeated JSON key')
        return vals
    return json.loads(path.read_text(), object_pairs_hook=distinct)


def integers(v, n):
    return type(v) is list and len(v) == n and all(type(z) is int for z in v)


def columns(rows):
    return tuple(sum(((r >> j) & 1) << i for i, r in enumerate(rows)) for j in range(5))


@cache
def maps(k):
    return tuple(tuple(sum(((m >> j) & 1) << perm[j] for j in range(k))
                       for m in range(1 << k)) for perm in permutations(range(k)))


def rep(cols, n):
    return min(tuple(sorted(g[c] for c in cols)) for g in maps(n))


@cache
def old_types(rows, cols):
    return tuple(t for t in multisets(range(1 << rows), cols) if rep(t, rows) == t)


def orbit_ledger():
    # Rows have five bits.  Quotient row-sorted tuples by all 120 column
    # permutations.  The column-mask representative only assigns a display ID.
    classes, representatives, sizes = {}, {}, {}
    for rows in multisets(range(32), 4):
        if rows in classes:
            continue
        name = rep(columns(rows), 4)
        require(name not in representatives, 'distinct orbits identified')
        representatives[name] = rows
        images = {tuple(sorted(g[r] for r in rows)) for g in maps(5)}
        require(not (images & classes.keys()), 'row orbits overlap')
        classes.update(dict.fromkeys(images, name))
        sizes[name] = len(images) * factorial(4) // prod(factorial(h) for h in Counter(rows).values())
    names = sorted(representatives)
    ids = {name:i for i, name in enumerate(names)}
    require(len(ids) == M and len(classes) == comb(35,4), 'orbit count')
    return ({r:ids[t] for r,t in classes.items()}, [representatives[t] for t in names],
            [sizes[t] for t in names])


def marked_events():
    # Recover the order of the old events from dimensions alone.  On
    # four old rows pick the lexicographically first tuple of row marks.
    n = 0
    one, two, line = defaultdict(list), defaultdict(list), defaultdict(list)
    for k, family in ((1, one), (2, two)):
        for t in old_types(4, 5-k):
            used = set()
            for marks in multisets(range(4), k):
                label = min((tuple(sorted(g[c] for c in t)),
                             tuple(sorted(g[1 << r] for r in marks))) for g in maps(4))
                if label not in used:
                    family[t].append((n, *marks))
                    used.add(label)
                    n += 1
    for t in old_types(3,5):
        for m in sorted(set(t)):
            line[t].append((n, t.index(m)))
            n += 1
    mark = {}
    # First row and first column distinguished, with the remaining 2 and
    # 3 positions exchangeable.  This maps exact labelled outcomes only.
    for f in range(8):
        for rest in multisets(range(8), 3):
            if (f,rest) == min((g[f],tuple(sorted(g[v] for v in rest)))
                               for g in maps(3) if g[1] == 1):
                mark[(f,)+rest] = len(mark)
    trans = {}
    for t in old_types(4,4):
        s = rep(columns(t)[:4], 4)
        if t < s:
            i = len(trans)//2
            trans[t], trans[s] = (i,-1), (i,1)
    fresh = {t:i+1 for i,t in enumerate(old_types(3,4))}
    boxes = {t:i for i,t in enumerate(old_types(2,3))}
    require((n, len(mark), len(trans), len(fresh), len(boxes)) ==
            (2040,536,250,87,13), 'event counts')
    return one, two, line, mark, trans, fresh, boxes


def flags(squares):
    col, row = defaultdict(list), defaultdict(list)
    require(type(squares) is list, 'squares array')
    for i, (old,v) in enumerate(squares):
        n = len(old)
        require(n in (3,5) and integers(old,n) and all(0 <= c < (16 if n == 3 else 4)
                                                     for c in old), 'old pattern')
        require(integers(v,16 if n == 3 else 32), 'direction')
        (col if n == 3 else row)[tuple(old)].append((i,v))
    return col,row


def add(tab, o, *c):
    entry = tab.get(o)
    if entry is None:
        tab[o] = list(c)
    else:
        for i, x in enumerate(c):
            entry[i] += x


def ledger(squares):
    ids, reps, sizes = orbit_ledger()
    one, two, line, mark, trans, fresh, boxes = marked_events()
    flagcols, flagrows = flags(squares)
    seen, hit = [0]*M, [0]*M
    F, C, E, B, S = ([{} for i in range(k)] for k in (2701,536,88,13,len(squares)))
    # One exhaustive pass.  Each row is a 5-bit integer, column 1 in bit 0.
    # Construct the five column masks by ORing disjoint contributions.
    contributions = [[tuple(((r >> j) & 1) << i for j in range(5)) for r in range(32)]
                     for i in range(4)]
    for r,s,t,u in product(range(32),repeat=4):
        o = ids[tuple(sorted((r,s,t,u)))]
        seen[o] += 1
        hit[o] += (r & s & 3) == 3
        p,q,y,z = contributions[0][r], contributions[1][s], contributions[2][t], contributions[3][u]
        ab = tuple(k|l for k,l in zip(p,q))
        abc = tuple(k|l for k,l in zip(ab,y))
        full = tuple(k|l for k,l in zip(abc,z))
        sub4, sub3 = full[:4], full[:3]
        # Fixed rows store the coefficients of N^4, N^3, N^2 in the
        # negative of the test times N^4, per unit of its multiplier.
        for i,j in one.get(sub4, ()):
            add(F[i],o,(full[4]>>j)&1,-1,0)
        for i,j,k in two.get(sub3, ()):
            d,h = (full[3]>>j)&1, (full[4]>>k)&1
            add(F[i],o,-d*h,d+h,-1)
        for i,j in line.get(abc, ()):
            add(F[i],o,(u>>j)&1,-1,0)
        if sub4 in trans:
            j, sign = trans[sub4]
            add(F[2576+j],o,sign,0,0)
        a,b,c = r>>4,u>>4,u&1
        marked = abc[:4]
        if marked in mark:
            j = mark[marked]
            add(F[2040+j],o,-a*c,a+c,-1)
            add(C[j],o,a*b*c,a,c,a*b,b*c,1)
        add(E[0],o,b,1)
        if marked in fresh:
            add(E[fresh[marked]],o,b,1)
        if ab[:3] in boxes:
            add(B[boxes[ab[:3]]],o,int((t & u & 24)==24),1)
        for i,v in flagcols.get(sub3,()):
            add(S[i],o,-v[full[3]]*v[full[4]])
        for i,v in flagrows.get(ab,()):
            add(S[i],o,-v[t]*v[u])

    require(seen == sizes and sum(seen)==2**20 and sum(hit)==2**16,'normalization')
    for rows,n,k in zip(reps,sizes,hit):
        count = sum(comb((a & b).bit_count(),2) for a,b in combinations(rows,2))
        require(60*k == count*n,'rectangle frequency')
    def total(row):
        return tuple(sum(col) for col in zip(*row.values(), strict=True))
    for i, row in enumerate(F):
        require(total(row) in (((8,-16,0), (16,-32,0), (-64,256,-256))
                               if i<2576 else ((0,0,0),)), 'degree/transpose total')
    require(all(total(row) == (32,128,128,64,64,256) for row in C),'marked total')
    require(all(total(row) == (size//2,size)
                for row,size in zip(E,[2**20]+[256]*87,strict=True)), 'edge total')
    require(all(total(row) == (2**10,2**14) for row in B), 'box total')
    require(all(total(row) == (-sum(v)**2,) for row,(_,v) in zip(S,squares,strict=True)),
            'square total')
    small = Counter(rep(pattern,2) for pattern in product(range(4), repeat=3))
    mult = [small[t] for t in boxes]
    require(sum(mult) == 64 and min(mult) > 0, '2 by 3 orbits')
    print('PASS 1048576 arrays, 1053 masses and rectangle frequencies, 2576 degree,',
          '125 transpose, 536 marked, 88 edge, 13 rectangle rows')
    print('PASS conditional squares by old column count', sorted(Counter(len(t) for t,_ in squares).items()),
          '2 by 3 orbit sizes',mult,flush=True)
    return sizes,hit,F,C,E,B,S,mult


def collect(data, weights, remove=''):
    _,_,F,C,E,B,S,_ = data
    f,c,e,b,s = weights
    # Coefficients of N^4, N^3, N^2, cap*N^2, e*N^2, target.
    v4,v3,v2,vc,ve,vb = vecs = [[0]*M for _ in range(6)]
    for w,row in zip(f,F,strict=True):
        if w:
            for o,(a4,a3,a2) in row.items():
                v4[o] += w*a4
                v3[o] += w*a3
                v2[o] += w*a2
    low = bool(s)
    for w,row in zip(c,C,strict=True):
        if w:
            for o,(abc,a,d,ab,bd,n) in row.items():
                vc[o] -= w*n
                v4[o] += w*abc
                if low and remove not in ('net','a'):
                    v4[o] -= w*ab
                    v3[o] += w*a
                if low and remove not in ('net','c'):
                    v4[o] -= w*bd
                    v3[o] += w*d
    for w,row in zip(e,E,strict=True):
        if w:
            for o,(a,n) in row.items():
                v4[o] += w*a
                v3[o] -= w*n
                ve[o] += w*n
    for w,row in zip(b,B,strict=True):
        if w:
            for o,(a,n) in row.items():
                v4[o] -= w*a
                vb[o] += w*n
    if low and remove != 'squares':
        for w,row in zip(s,S,strict=True):
            if w:
                for o,(a,) in row.items():
                    v4[o] += w*a
    return vecs


class Poly:
    """Ordinary power basis on the entire segment."""
    def __init__(self, *v):
        self.v = v

    def __add__(self,other):
        a,b = self.v, aspoly(other).v
        out = [0]*max(len(a),len(b))
        for v in (a,b):
            for i,x in enumerate(v):
                out[i] += x
        return Poly(*out)

    def __sub__(self,other):
        return self+other*(-1)

    def __rsub__(self,other):
        return other+self*(-1)

    def __mul__(self,other):
        a,b = self.v,aspoly(other).v
        out = [0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                out[i+j] += x*y
        return Poly(*out)

    def __pow__(self,k):
        return prod([self]*k, start=Poly(1))

    __radd__ = __add__
    __rmul__ = __mul__


def aspoly(x):
    return x if isinstance(x,Poly) else Poly(x)


def interval(doc):
    require(type(doc['x']) is list and len(doc['x']) == 2 and
            all(type(s) is str for s in doc['x']), 'endpoints')
    return tuple(map(Q,doc['x']))


@cache
def converter(m):
    # Local parameter v in [0,1] gives u=(h+v)/m on piece h.
    # The i-th degree-eight Bernstein coefficient of v^k is C(i,k)/C(8,k).
    # All entries are integers after multiplication by 'scale'.
    d = lcm(*(comb(8,k) for k in range(9)))
    scale = d*m**8
    matrix = []
    for h in range(m):
        for i in range(9):
            row = tuple(m**(8-j)*sum(comb(j,k)*h**(j-k)*comb(i,k)*(d//comb(8,k))
                                     for k in range(min(i,j)+1)) for j in range(9))
            matrix.append(row)
        # Verify the image of each monomial by expanding back into powers
        # of v on this piece, including every zero above its degree.
        for j in range(9):
            for k in range(9):
                got = sum(matrix[-9+i][j]*comb(8,i)*comb(8-i,k-i)*(-1)**(k-i)
                          for i in range(k+1))
                want = d*m**(8-j)*comb(j,k)*h**(j-k) if k<=j else 0
                require(got == want,'monomial recovery')
    return matrix,scale


def local(power, data, m):
    polys, base = power
    mat, scale = converter(m)
    least, where, nonpos = None, None, 0
    for o, (p,mass) in enumerate(zip(polys,data[0],strict=True)):
        vals = [sum(x*y for x,y in zip(row,p,strict=True)) for row in mat]
        nonpos += sum(c<=0 for c in vals)
        low = min(vals)
        if least is None or low*least.denominator < mass*least.numerator:
            least = Q(low,mass)
            where = divmod(vals.index(low),9) + (o,)
    return least/(base*scale), where, nonpos

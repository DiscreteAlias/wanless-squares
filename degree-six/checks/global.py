"""Independent integer spot checks and finite budget enumeration for the degree-six theorem.

Usage: python3 global.py. No input, dependencies, or output files.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

def regular(A, d=6):
    n = len(A)
    assert all(len(row) == d for row in A)
    assert Counter(j for row in A for j in row) == Counter({j:d for j in range(n)})

def count(A):
    # Every old occurrence of a column pair gives a square with the new row.
    old = Counter()
    total = 0
    for row in A:
        for pair in combinations(sorted(row), 2):
            total += old[pair]
            old[pair] += 1
    return total

def cost(A):
    regular(A)
    # For two six-sets the symmetric difference has size 2(6-c).
    F = sum(len(x ^ y)*len(x & y) for x,y in combinations(A,2))
    assert F == 150*len(A)-4*count(A)
    return F

def join(A, B):
    return [set(row) for row in A] + [{j+len(A) for j in row} for row in B]

def E(n, d=6):
    assert n >= d
    if d == 0:
        return [set() for _ in range(n)]
    if n >= 2*d:
        return join([set(range(d)) for _ in range(d)], E(n-d,d))
    return [set(range(n))-row for row in E(n,n-d)]

def block(A):
    return max(Counter(map(frozenset,A)).values()) == 6

def chain(A):
    classes = Counter(map(frozenset,A))
    return any(s == 5 and any(len(x & y)==5 for y in A) for x,s in classes.items())

def connected(A):
    cols = set(A[0])
    while True:
        other = set().union(*(row for row in A if row & cols))
        if other == cols:
            return len(cols) == len(A)
        cols = other

def f(c):
    return c*(6-c)

M = tuple(count(E(n)) for n in range(6,12))
H = tuple(cost(E(n)) for n in range(6,12))
assert M == (225,210,204,216,231,300)
assert H == (0,210,384,486,576,450)
for n in range(6,61):
    A = E(n)
    assert cost(A) == H[n%6]
    assert count(A) == 225*(n//6-1)+M[n%6]
    if 6 <= n <= 11:
        assert connected(A)
print('M, H and candidates through order 60:', M, H)

# Exhaustive overlap caps, distributing exactly d(d-1) among m-1 other rows.
for n,d,expected in [(9,3,[3,4,6]), (10,4,[12,13,15,18]), (11,5,[30,31,33,36,40])]:
    caps = [-1]*d
    for part in combinations_with_replacement(range(d+1),n-1):
        if sum(part)==d*(d-1):
            twins = part.count(d)
            caps[twins] = max(caps[twins], sum(comb(t,2) for t in part))
    assert caps == expected
    print('Degree', d, 'caps by number of twins:', caps)
    if d > 3:
        single = max((d-1)*(comb(a,2)+comb(d-a,2)) for a in range(1,d))
        assert (d-1)*caps[d-2]+2*single+(n-d-1)*caps[d-3] < 2*count(E(n,d))
for n,d in [(7,1),(8,2),(9,3),(10,4),(11,5),(6,2),(6,1)]:
    B = E(n,d)
    regular(B,d)
    h = n-2*d
    assert count([set(range(n))-row for row in B])-count(B) == comb(n,2)*comb(h,2)+h*n*comb(d,2)

def sharp(h, copies):
    # The row groups allocated to a set need not be a component.
    A = []
    t = 9-copies
    for i in range(h):
        A += [set(range(6*i,6*i+6)) for _ in range(copies)]
        nxt = (i+1)%h
        A += [set(range(6*i,6*i+t)) | set(range(6*nxt+t,6*nxt+6)) for _ in range(6-copies)]
    return A

for h in range(2,9):
    for g in [4,5]:
        A = sharp(h,g)
        assert not block(A) and not chain(A) and connected(A) and cost(A)==160*h

def cyclic(m):
    return [{(i+k)%m for k in range(6)} for i in range(m)]

def residual(m, present):
    # Deficiencies are row and column 0. Keep (0,0) via a reverse two-edge swap.
    R = cyclic(m)
    if present:
        assert m >= 7
        R[0].remove(5)
        R[-1].remove(0)
        R[-1].add(5)
    else:
        R[0].remove(0)
    return R

def augment(R):
    # The sixth special row uses exterior column 0. Residual row 0 gets x.
    m = len(R)
    A = [set(row) for row in R]
    A[0].add(m)
    A += [set(range(m,m+6)) for _ in range(5)] + [{0}|set(range(m+1,m+6))]
    return A

def repaired(R):
    if 0 not in R[0]:
        B = [set(row) for row in R]
        B[0].add(0)
        yield None, None, B
        return
    for u,row in enumerate(R):
        if 0 not in row:
            for v in sorted(row-R[0]):
                B = [set(other) for other in R]
                B[u].remove(v)
                B[u].add(0)
                B[0].add(v)
                yield u, v, B

def check_repair(R):
    A = augment(R)
    assert not block(A) and chain(A)
    n0 = count(A)
    assert n0-count(R)==200
    f0 = cost(A)
    losses = []
    for u,v,B in repaired(R):
        loss = n0-count(B)
        assert f0-cost(B)==900-4*loss >= 4
        losses.append(loss)
    assert losses
    return losses

losses = []
for m in range(6,21):
    for present in ([False,True] if m>6 else [False]):
        losses += check_repair(residual(m,present))
# A switched pair has no complete block and contains edges in exactly 24 squares.
G = augment(residual(6,False))
assert cost(G)==200 and not block(G) and chain(G)
R = join(residual(7,True), G)
losses += check_repair(R)
assert max(losses)==224
print('Sharp cycles at h=2..8, switched pair at n=12 and',len(losses),'block-free repairs checked.')
print('Worst loss',max(losses),'is attained at n=25 by the following choice:')
A = augment(R)
u,v,B = next((u,v,B) for u,v,B in repaired(R) if count(A)-count(B)==224)
print('  zero-based (u,v) =', (u,v), 'N before/after', (count(A),count(B)), 'F before/after', (cost(A),cost(B)))
# Negative control: keeping an intact J6 permits a 25-square edge and zero cost improvement.
R = join(residual(7,True),E(6))
A = augment(R)
assert block(A) and any(cost(A)==cost(B) for _,_,B in repaired(R))

# Residue cutoffs use strict comparison. Equality with the candidate also must be excluded.
pending = []
for r in range(1,6):
    n = 12+r
    while 80*n <= 3*H[r]:
        pending.append(n)
        n += 6
    print('Residue',r,'cutoff',Fraction(3*H[r],80),'first automatically strict order',n)
assert pending == [14,15,16]

# Enumerate sorted lists, independent of multiplicity loops. At most 7 parts can
# cost <=36, since every positive contact with a different row class costs >=5.
profiles = []
for p in range(1,8):
    for a in combinations_with_replacement(range(1,6),p):
        m = sum(map(f,a))
        if sum(a)%6 or m>36:
            continue
        g = 6-sum(a)//6
        if 1 <= g <= 5:
            assert p<=6
            profiles.append((g,m,a))
assert len(profiles)==43
small = defaultdict(set)
for g,m,a in profiles:
    if 3*m < 80:
        small[g].add(''.join(map(str,a[::-1])))
assert small[3]=={'5553','5544'} and small[4]=={'552','5511','543','444','5421'}
assert not small[1] and not small[2]

def bound(n,g,m,a):
    # Count the forced exterior occupants by layers instead of pairwise minima.
    b = [6-t for t in a]
    z = n-g-len(a)
    k = 18-n
    spare = [6-sum(w>=j for w in b) for j in range(1,6)]
    L = [sum(spare[:w]) for w in b]
    K = [5*z if t==1 else t*l for t,l in zip(a,L)]
    Y = sum(max(m,g*f(t)+q) for t,q in zip(a,K))
    Z = max(z*m, sum(K)+k*(6*z*(z-6)+sum(L)))
    return g*m+Y+Z

for n,number,minimum,guarantee,cap in [(14,15,472,392,427),(15,28,498,498,438),(16,43,584,584,454)]:
    h = H[n%6]
    rows = [(bound(n,g,m,a),g,m,a) for g,m,a in profiles if n*m<=h]
    assert len(rows)==number
    if n==16:
        assert [row for row in rows if row[0]<=h]==[(534,1,30,(5,)*6)]
        mixed = min(sum(map(f,d)) for d in combinations_with_replacement(range(6),10) if sum(d)==6)
        assert mixed==10
        assert min(534+7*mixed,H[1]+H[3])>=minimum
        rows = [row for row in rows if row[0]>h]
    assert min(rows)[0]==minimum
    excluded = 2*(h//(2*n)+1)
    assert min(n*excluded,minimum)==guarantee
    assert (150*n-guarantee)//4==cap
    print('n',n,'profiles',number,'minimum after special case',minimum,'excluded m starts',excluded,'F >=',guarantee,'N <=',cap)

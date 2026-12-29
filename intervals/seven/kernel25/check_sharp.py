"""Independent exact checks of the Euclidean row and kernel bounds.

Use Python 3.10+ with assertions enabled, no third-party dependencies.
Grid enumeration uses class totals. These are sufficient statistics for all
three quantities Q, the linear functional, and distance to the row set.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, lcm

if not __debug__:
    raise RuntimeError("enable assertions")


def pattern(n, d):
    """Construct reduced symmetric rows and the terminal block data.

    Encode each index by its leaf in the tree of contiguous complete blocks.
    Between different leaves adjacency is determined by the parity of the
    complement steps above the first leaf to separate. On a single leaf
    it has the opposite value.
    """
    leaves = []
    flip = 0
    while True:
        q, r = divmod(n, d)
        for _ in range(q if not r else q - 1):
            leaves.append((d, flip))
        if not r:
            break
        n, d, flip = d + r, r, 1 - flip
    mass = [m for m, _ in leaves]
    B = [[leaves[min(i, j)][1] ^ (i == j) for j in range(len(mass))]
         for i in range(len(mass))]
    return mass, B, q, flip


def solve(A, rhs):
    """Compute the unique weights by solving the row equalities."""
    H = [list(map(F, row)) + [F(i==j) for j in range(len(A))] + [F(t)]
         for i,(row,t) in enumerate(zip(A, rhs))]
    for j in range(len(H)):
        i = next(i for i in range(j, len(H)) if H[i][j])
        H[j], H[i] = H[i], H[j]
        H[j] = [u / H[j][j] for u in H[j]]
        for i in range(len(H)):
            if i != j and H[i][j]:
                H[i] = [u-H[i][j]*v for u,v in zip(H[i], H[j])]
    return [row[-1] for row in H], [row[len(A):-1] for row in H]


def vectors(n, d, w):
    """All bounded compositions, i.e. every possible class mass vector."""
    a = [0] * len(w)
    def rec(i, total, left):
        if i == len(w)-1:
            a[i] = total
            yield tuple(a)
        else:
            for v in range(max(0, total-left+w[i]), min(w[i], total)+1):
                a[i] = v
                yield from rec(i+1, total-v, left-w[i])
    yield from rec(0, d, n)


def expected_ties(w, B, q, flip, g, T):
    """All predicted equality vectors for the sharp bound on this grid."""
    ties = {tuple(u*v for u,v in zip(w,b)) for b in B}
    left = len(w)-q
    pre = tuple(w[i]*B[-1][i] for i in range(left))
    for k in range(2, q+1):
        if g*T % k == 0:
            for choices in combinations(range(q), k):
                values = [(g*T//k)*(j in choices) for j in range(q)]
                if flip:
                    values = [g*T-x for x in values]
                ties.add(pre+tuple(values))
    return ties


def run():
    pairs = entries = 0
    tested = {t: [0, 0, 0] for t in range(1,5)}
    for n in range(2, 65):
        for d in range(1, n):
            g = gcd(n,d)
            m, B, q, flip = pattern(n,d)
            ids = range(len(m))
            support = [[j for j in ids if row[j]] for row in B]
            assert len(set(map(tuple,B))) == len(m) and q >= 2
            C = [[m[j]*row[j] for j in ids] for row in B]
            assert all(sum(a)==d for a in C) and sum(m)==n
            G = [[sum(a[j] for j in J) for J in support] for a in C]
            rhs = [sum(v*x*x for v,x in zip(m,row)) for row in G]
            prices, invC = solve(C,rhs)
            inverse = [[m[i]*x for x in row] for i, row in enumerate(invC)]
            for i in ids:
                assert sum(map(abs, inverse[i])) == 2-F(m[i],d)
                for j in ids:
                    x = inverse[i][j]
                    assert x == inverse[j][i]
                    if B[i][j]:
                        assert x >= F(m[i]*m[j],d*d)
                    else:
                        assert x <= 0
            den = lcm(*(z.denominator for z in prices))
            p = [int(den*z) for z in prices]
            assert all(sum(a[j]*p[j] for j in ids)==den*b for a,b in zip(C,rhs))
            assert 12*min(p) > 7*den*d*d and max(p) <= den*d*d
            if n<2*d:
                assert max(p) <= den*(d*d-g*g)
            values = [[], []]
            for i in ids:
                for j in ids:
                    K = sum(G[i][k]*m[k] for k in support[j])
                    values[B[i][j]].append(2*den*K-p[i]-p[j])
            lo, hi = min(values[1]), max(values[0])
            assert lo-hi == den*2*g*g
            quotient, remainder = divmod(n,d)
            if quotient >= 2 and remainder:
                assert (lo == 0) == (d % remainder == 0)
                for i in range(quotient-1):
                    for j in ids:
                        if i != j:
                            assert not B[i][j] and -p[i]-p[j] < hi
            pairs += 1
            entries += n*n
            if (n,d)==(27,10):
                print("27 10 multiplicities",m,"weights",p,"/",den)
                print("27 10 min occupied, max empty",F(lo,den),F(hi,den))
            for t, limit in enumerate([28,20,14,12], start=1):
                if n>limit and not ((n,d)==(27,10) and t<=3):
                    continue
                w = [t*v for v in m]
                remaining = expected_ties(w, B, q, flip, g, t)
                row_ties, extra = 0,0
                count = labelled = 0
                for a in vectors(n*t,d*t,w):
                    y = [sum(a[j] for j in J) for J in support]
                    dist = d*t-max(y)
                    slack = t*sum(x*v for x,v in zip(a,p))-den*sum(v*u*u for v,u in zip(m,y))
                    bound = den*t*g*g*dist
                    assert slack>=bound
                    if slack==bound:
                        remaining.remove(a)
                        if dist: extra+=1
                        else: row_ties+=1
                    count += 1
                    if t==1:
                        mult=1
                        for i,j in zip(w,a):
                            mult*=comb(i,j)
                        labelled+=mult
                assert not remaining and row_ties==len(m)
                if t==1:
                    assert labelled==comb(n,d)
                tested[t][0]+=count
                tested[t][1]+=row_ties
                tested[t][2]+=extra
                if (n,d)==(27,10):
                    print("27 10 denominator, vectors, row ties, positive-distance ties",t,count,row_ties,extra)
    print("Kernel and inverse checks, pairs and expanded entries",pairs,entries)
    print("Grid denominators -> [vectors, row ties, positive-distance ties]",tested)
    print("PASS")

if __name__ == "__main__":
    run()

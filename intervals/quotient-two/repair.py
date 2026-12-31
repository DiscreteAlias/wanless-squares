"""Exact growth constants, small complement identities and an alternating repair."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def constants():
    lo, hi, b = Q(22, 43), Q(3, 5), Q(1, 25)
    assert 2-1/lo == Q(1, 22) and 2-1/hi == Q(1, 3)
    for w in (Q(1, 22), Q(9, 70), Q(".23"), Q(1, 3)):
        h = min(Q(".61")*w, Q(".027")+Q(".40")*w, Q(".119"))
        assert 0 < Q(".14")*w < Q(".225")*w < Q(".31")*w < h < Q(1, 8)
    a, r, u, y = 1+b, Q(".626"), Q(".14")/3, Q(2, 3)
    assert y-b > r and 1-u/r > Q(".925")
    assert r-u > a*(a-Q(".925"))
    gain = y+y*y-Q(".14")*(3+2*a*a+(4+b)*y-y*y+Q(".28")*(1-y))
    assert gain == Q(".060352") > Q(".059")
    assert 1+2*y-Q(".14")*(4+b-2*y-Q(".28")) > 0
    assert 4*Q(1, 2)**3*Q(".059")/22 > Q(1, 750) > (hi*b)**2
    p = Q(".016")
    assert p < b/2 and 4*p*p < Q(1, 4) and 4*p < 3
    print("Outside bracket", gain)


def trace(rows):
    return sum((x & y).bit_count()**2 for x in rows for y in rows)


def complements():
    # Clear normalized fourth moments by d^4. Rows are bit masks.
    count = 0
    for n in range(1, 5):
        for rows in product(range(1 << n), repeat=n):
            rr = [x.bit_count() for x in rows]
            cc = [sum((x >> j) & 1 for x in rows) for j in range(n)]
            A = trace(rows)
            B = trace([x ^ ((1 << n)-1) for x in rows])
            for d in range(max((n+1)//2, *rr, *cc), n+1):
                h = n-d
                f, g = [d-t for t in rr], [d-t for t in cc]
                u, W = sum(f), sum(t*t for t in f+g)
                P = sum(f[i]*g[j] for i, x in enumerate(rows)
                        for j in range(n) if not x & (1 << j))
                assert A == (d**4-h**4+B-4*(d*d-d*h+h*h)*u
                             + 2*(d-h)*W+2*u*u-4*P)
                assert B <= n*h**3+3*h*h*u+h*W+P
                assert n*d**3-A+d*W >= h*n*(d-h)*d+(2*d*d-2*d*h+h*h)*u-2*u*u
                paths = sum(rr[i]*cc[j] for i, x in enumerate(rows)
                            for j in range(n) if x & (1 << j))
                assert paths >= n*d**3-3*d*d*u+d*W
                count += 1
    print("Subregular complement checks", count)


def demands():
    # One instance of the local filling problem. No optimality is assumed.
    D, n = 25, 42
    zone, other = range(1, 18), range(18, 42)
    edges = {(0, 0)} | {(0, z) for z in other} | {(z, 0) for z in other}
    edges.update(product(zone, other))
    edges.update(product(other, zone))
    edges.update((i, j) for i, j in product(other, repeat=2) if (j-i) % 24 < 7)

    def degrees():
        return [[sum(pair[k] == i for pair in edges) for i in range(n)] for k in (0, 1)]

    before = degrees()
    assert before == [[25]+[24]*17+[25]*24]*2
    assert Q(n*D-len(edges), D**2) == Q(17, 625) < Q(".14")*(2-Q(n, D))
    assert Q(1, D) == Q(".04")
    R = {i for i in range(n) if (i, 0) not in edges}
    C = {j for j in range(n) if (0, j) not in edges}
    assert (0, 0) in edges and not any(e in edges for e in product(R, C))
    S = {i for i, j in edges if j in C}
    V = {j for i, j in edges if i in R}
    holes = sorted(set(product(S, V))-edges)
    assert len(holes) == 408
    s, v = holes[0]
    r = min(i for i in R if (i, v) in edges)
    c = min(j for j in C if (s, j) in edges)
    drop, add = {(s, c), (r, v)}, {(0, c), (s, v), (r, 0)}
    assert drop <= edges and not (add & edges)
    edges.difference_update(drop)
    edges.update(add)
    target = [[t+(i == 0) for i, t in enumerate(shore)] for shore in before]
    assert degrees() == target
    # Supply one further unit of degree to every other row and column.
    last = {(i, i) for i in zone} | {(i, 18+(i-18+8) % 24) for i in other}
    assert not last & edges
    edges.update(last)
    assert degrees() == [[26]+[25]*17+[26]*24]*2
    print("Chosen demands need two deletions. Middle choices", len(holes))


if __name__ == "__main__":
    constants()
    demands()
    complements()

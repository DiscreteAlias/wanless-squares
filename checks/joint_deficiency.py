"""Integer certificate for docs/joint-deficiency.md. Python standard library."""
from functools import lru_cache
from itertools import combinations_with_replacement, product

d, s, m = 9, 4, 5
H, R = s*m, 260
D = m*d**3 - m**4 - R


def check(ok):
    if not ok:
        raise ValueError("joint deficiency comparison failed")


def ceildiv(a, b):
    return -(-a // b)


def cap(k, c, score):
    edges = (k*d + m)*d - c
    check(edges > 0 and c >= 0)
    u = (D + score - d*d*c) // edges
    check(4*u <= d*d)
    return u


def removal(e, h):
    check(2 <= e and 4*e <= d*d)
    if h < 0:
        return 2*(d*d-e)*h
    return (2*d*d+4*e)*e*h // (d*d)


def loss(f):
    return max((2*m*m-f)*f, 4*m*m*f-(2*m-3)*(f*f+f)-2*f*f-3*f)


@lru_cache(None)
def initial(c):
    """Old regular first step, optimizing the two regime bounds together."""
    def regime(t, threshold):
        def line(a, b, limit):
            if not t and c >= d and a >= threshold:
                return 2*(d*d-c)-a
            top = min(limit, c+1-a, d-b, d-ceildiv(c, d))
            return max(2*d*a + (t-2)*a*b + 2*c + (2*d-(3+t)*a)*g
                       for g in range(1, top+1))
        sizes = range(1, 1+(d//2 if t else d-1))
        return max(c*(-4*d*d+2*c+2*d*(a+b)-3*a*b
                      + line(a, b, d) + line(b, a, d if t else (d-1)//2))
                   for a, b in product(sizes, repeat=2) if a+b <= c+1)

    return min(removal(c, c), *(max(regime(t, j) for t in (0, 2))
                                for j in (d-2, d-1)))


def first(c, support, pair_cap):
    """Whole-block price t, fixed first maxima A,B, paired crossing degrees g,l."""
    def bound(A, B, t):
        return max(c*(-4*d*d+6*c+4*d*(a+b)+(2*t-7)*a*b
                      + (2*d-(3+t)*a)*g + (2*d-(3+t)*b)*ell)
                   for a in range(1, A+1) for b in range(1, B+1)
                   for g in range(1, 1+min(d-B, c+1-a))
                   for ell in range(1, 1+min(d-A, c+1-b, pair_cap-g)))

    sizes = range(ceildiv(c, d), support+1)
    return max(min(bound(A, B, t) for t in (0, 2))
               for A, B in product(sizes, repeat=2) if A+B <= c+1)


@lru_cache(None)
def line(a, b, t, limit, count, e, f):
    if not count:
        return 0
    p = min(a, m, count)
    top = min(limit, count, e+1-a, s+f)
    return t*a*b + max(2*(d-a)*g+2*p*min(m, d-g)+p*g-t*a*g
                       for g in range(1, top+1))


def squares(c, e, h, f):
    """Yield old upper bounds with both maximum hole degrees fixed."""
    for y in range(max(0, e-c), 1+(e+h)//2):
        x = e+h-y
        if x > min(e, H+f):
            continue

        def fixed(A, B, t):
            corners = [[], [], [], []]
            for a in range(1, A+1):
                for b in range(1, B+1):
                    val = 2*d*(a+b)-4*a*b+min(e, a*b)
                    X = line(a, b, t, d-B, x, e, f)
                    Y = line(b, a, t, d-A, y, e, f)
                    for row, value in zip(corners, (val, val+X, val+Y, val+X+Y-4*a*b)):
                        row.append(value)
            v = list(map(max, corners))
            return -4*d*d*e+2*e*e+4*x*y + max(
                (z-h)*v[0]+(x-z)*v[1]+(y-z)*v[2]+z*v[3]
                for z in range(max(h, 0), y+1))

        lo = ceildiv(e, d)
        for A in range(lo, 1+min(e, d-ceildiv(y, m), m+e-x)):
            for B in range(lo, 1+min(e+1-A, d-ceildiv(x, m), m+e-y)):
                yield A, B, fixed(A, B, 0), fixed(A, B, 2)


def survivors(Q):
    states = {c: initial(c) for c in range(2, 1+cap(Q, 0, 0))}
    for k in range(Q-1, 1, -1):
        new = {}
        for c, S in states.items():
            u = cap(k, c, S)
            if u < 2:
                continue
            for h in range(max(-u, 2-2*c, -c), u+1):
                score = S + removal(u, h)
                new[c+h] = max(new.get(c+h, score), score)
        states = new

    for c, S in sorted(states.items()):
        u = cap(1, c, S)
        for e in range(max(2, ceildiv(c, Q-1)), u+1):
            for h in range(max(-e, e-2*c, H-c), e+1):
                f = c+h-H
                if f > m*m or S+removal(e, h)-loss(f) < R:
                    continue
                check(e+h+2*c >= 2*(d//2)*(d-d//2))
                upper = max((min(v, w) for _, _, v, w in squares(c, e, h, f)),
                            default=None)
                if upper is not None and S+upper-loss(f) >= R:
                    yield Q, c, e, h, f, S, upper, S+upper-loss(f)-R


def terminal(c, e, h, f):
    check(e == h == 17)
    values = list(squares(c, e, h, f))
    check(max(min(u, v) for A, B, u, v in values if (A, B) != (2, 2)) == 323)
    check([v for A, B, _, v in values if A == B == 2] == [493])
    G, slope = d-2, 2*d-5*2
    for a in (1, 2):
        w = [2*(d-a)*g+2*a*min(m, d-g)+a*g-2*a*g for g in range(1, G+1)]
        check(all(v-u >= slope for u, v in zip(w, w[1:])))
    # Direct independent minimization over the exterior degree sequences.
    rem = e % G
    cost = min(sum(g*(G-g) for g in seq)
               for seq in combinations_with_replacement(range(G+1), m)
               if sum(seq) == e)
    check(cost == rem*(G-rem) == 12)
    check(493-2*slope*cost == 301)
    return max(323, 301)


def comparison():
    check(D == 2760 and R == 2*4**4+4-4**4)
    old = [row for Q in range(2, 15) for row in survivors(Q)]
    check([(Q, c, S, gap) for Q, c, _, _, _, S, _, gap in old] == [
        (2, 8, 8, 16), (2, 9, 63, 32), (2, 13, 260, 93),
        (3, 8, 8, 16), (3, 9, 63, 32), (3, 10, 87, 19), (3, 11, 112, 9)])
    print("Old excesses", [row[-1] for row in old])
    tests = {8: (8, 8, 8, -184), 9: (63, 63, 63, -54), 13: (403, 117, 403, 117)}
    coupled, last = [], []
    for Q, c, e, h, f, S, upper, _ in old:
        check(e == h == 17 and upper == 493)
        if Q == 2:
            bounds = tuple(first(c, n, p) for p in (2*d, 2*s+f+1) for n in (d-1, m))
            check(bounds == tests[c])
            improved = min(S, bounds[-1])
            check(cap(1, c, improved) == 16)
            coupled.append(improved+upper-loss(f)-R)
        last.append(S+terminal(c, e, h, f)-loss(f)-R)
    check(coupled == [-176, -85, -50])
    check(last == [-154, -138, -77, -154, -138, -151, -161])
    print("Joint first bound with old terminal estimate", coupled)
    print("Terminal concentration alone", last)
def margins():
    # All 3 by 5 crossing matrices vs the prefix test, including impossible pairs.
    rows = list(combinations_with_replacement(range(6), 3))
    cols = list(combinations_with_replacement(range(4), 5))
    seen = set()
    for bits in product((0, 1), repeat=15):
        a = tuple(sorted(sum(bits[i:i+5]) for i in range(0, 15, 5)))
        b = tuple(sorted(sum(bits[j::5]) for j in range(5)))
        seen.add((a, b))
    for a, b in product(rows, cols):
        ok = sum(a) == sum(b) and all(
            sum(a[-k:]) <= sum(min(k, z) for z in b) for k in range(1, 4))
        check(ok == ((a, b) in seen))

    # Test the two-shore union bound on every 2 by 2 hole pattern and subset pair.
    subsets = [(), (0,), (1,), (0, 1)]
    tight = False
    for bits in product((0, 1), repeat=4):
        f = sum(bits)
        for I, J in product(subsets, repeat=2):
            total = sum(bits[2*i+j]*((i in I)+(j in J)) for i, j in product(range(2), repeat=2))
            check(total <= f+min(f, len(I)*len(J)))
            tight |= len(I) == len(J) == 1 and total == f+1 and f > 1
    check(tight)
    print("Crossing margins", len(seen), "feasible out of", len(rows)*len(cols))


def graphs():
    # Degree-five optimum on 14, complemented on the entire side.
    def inner(i, j):
        if min(i, j) < 5:
            return max(i, j) < 5
        if max(i, j) < 10:
            return i == j
        return min(i, j) < 10

    for q in range(1, 9):
        n = q*d+m
        def adjacent(i, j):
            if min(i, j) < 14:
                return max(i, j) < 14 and not inner(i, j)
            return (i-14)//d == (j-14)//d
        rows = [{j for j in range(n) if adjacent(i, j)} for i in range(n)]
        check(all(len(row) == d for row in rows))
        check(all(sum(j in row for row in rows) == d for j in range(n)))
        common = (len(row & other) for i, row in enumerate(rows) for other in rows[:i])
        squares_count = sum(z*(z-1)//2 for z in common)
        check(4*squares_count + n*d*(2*d-1) == q*d**4+885)
    print("Candidate counts and both shores checked for q = 1 through 8")


if __name__ == "__main__":
    comparison()
    margins()
    graphs()

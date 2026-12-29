"""Rational and direct finite controls for the near-one theorem.

Count ordered walks by their number of external steps and check the
comparison using graph scores computed independently by row overlaps.
"""
from fractions import Fraction as Q
from itertools import product


def check(test, data):
    if not test:
        raise ArithmeticError(data)


def constants():
    u = Q(1, 100)
    D, B = 3*u, 30*u
    check(1-Q('.10')/Q('.72')-B > Q('.56'), "row mass")
    check(u+B+(D/Q('.72')+B)/Q('.56') < 1, "number of groups")
    good = D/(Q('.72')*(1-B))
    check(good < Q('.06') and (D+good)/(1-B) < Q('.128'), "partition")
    tau = Q('.128')
    check(Q('6.1')+Q('1.1')**3*tau+Q('2.2') <= Q('8.5'), tau)
    for bound in map(Q, ('4.40', '2.47', '2.24', '2.22')):
        check(4/(2-Q('8.5')*tau) <= bound, bound)
        tau = bound*u
    check(tau/(1-tau) <= Q('2.28')*u, "offsets")
    check(tau-u+2*(Q('2.28')*u)**2 <= Q('1.33')*u, "holes")
    for a in (Q('1.4'), Q('2.28')):
        check(a/Q('1.023') > 1+Q('.0084')*(24*a*a-Q('5.96')), a)

    def ell(a, b):
        A, H = a*u, b*u
        return 2-26*A-8*A*A-(9+8*A)*H
    check(ell(Q('2.28'), Q('1.33')) > Q('1.25'), "loss")
    check((24*Q('1.4')**2-Q('5.96'))*u/Q('1.25') < Q('.33'), "first reduction")
    for bounds in (('1.4', '.33', '1.60', '12.87', '.09', '1.12'),
                   ('1.12', '.09', '1.69', '3.02', '.03', '1.05')):
        a, b, loss, top, h, new = map(Q, bounds)
        rhs = (3*(a*(2+Q('2.1')*b)+(Q('2.1')*b)**2)+Q('.33')*a**3
               +Q('.0006')*a**4+10*a*b+5*b*b-Q('5.96'))
        check(ell(a, b) > loss and rhs < top and top*u/loss < h, bounds)
        rate = 1+Q('1.05')*h
        check(rate/(1-rate*u) < new, bounds)
    A, H = Q('1.05')*u, Q('.03')*u
    check(ell(Q('1.05'), Q('.03')) > Q('1.70'), "improved loss")
    check(4*A*A <= Q('.05')*u, "quadratic tail")
    check(2*Q('2.1')*u+Q('1.5')*Q('2.1')**2*H+4*A <= 9*u, "quadratic holes")
    for delta, h in ((1, 0), (0, 1)):
        W = Q('1.02')*delta+2*h
        small = (W+2*h)/(2-4*A)
        K = 2*small+4*h/(1-A)+2*(delta+Q('2.1')*h)
        check(K <= Q('3.5')*delta+14*h, "edit")
        check(2*W+Q('1.02')*K+h <= 6*delta+20*h, "flow")
        check(W+(4+3*A)*K+4*h <= 16*delta+63*h, "regularization")
    check(186*A*A < Q('2.85')*u, "tail gain")
    check(27*u+686*A*A+40*A+20*H < Q('1.70'), "hole gain")
    print("Partition and strict comparison constants passed")


def resize(grid, side, target):
    # Crop or pad with zeros. Delete excess, then augment at deficient pairs.
    rows = [{j for j in line if j < side} for line in grid[:side]]
    rows += [set() for _ in range(side-len(rows))]
    cols = [set() for _ in rows]
    for i, row in enumerate(rows):
        for j in row:
            cols[j].add(i)

    def cut(i, j):
        rows[i].remove(j)
        cols[j].remove(i)

    def add(i, j):
        check(j not in rows[i], (i, j))
        rows[i].add(j)
        cols[j].add(i)

    for i, row in enumerate(rows):
        while len(row) > target:
            cut(i, min(row))
    for j, col in enumerate(cols):
        while len(col) > target:
            cut(min(col), j)
    indirect = 0
    while True:
        low = [i for i, row in enumerate(rows) if len(row) < target]
        if not low:
            break
        short = {j for j, col in enumerate(cols) if len(col) < target}
        i = next((i for i in low if short-rows[i]), None)
        if i is not None:
            add(i, min(short-rows[i]))
            continue
        i, j = low[0], min(short)
        k = next(k for k, row in enumerate(rows) if j not in row)
        l = min(rows[k]-rows[i])
        cut(k, l)
        add(i, l)
        add(k, j)
        indirect += 1
    check(all(len(x) == target for x in rows+cols), (side, target))
    return rows, indirect


def controls():
    count = indirect = 0
    for bits in range(1 << 9):
        grid = [{j for j in range(3) if bits >> (3*i+j) & 1} for i in range(3)]
        for side in (2, 3, 4):
            for k in range(side):
                output, steps = resize(grid, side, k)
                indirect += steps
                cropped = [x & set(range(side)) for x in grid[:side]]
                F = sum(abs(len(x)-k) for x in cropped)+max(0, side-3)*k
                F += sum(abs(sum(j in row for row in cropped)-k) for j in range(side))
                check(sum(len(a-b) for a, b in zip(cropped, output)) <= 3*F, bits)
                count += 1
    check(indirect > 0, "no indirect steps")
    print("Regularizations and indirect moves:", count, indirect)


def profile(blocks, d):
    # A row is a pair of bit masks for internal and external neighbors.
    rows = []
    cols = [0]*sum(len(block[0]) for block in blocks)
    starts = [0]
    for diagonal, _ in blocks:
        starts.append(starts[-1]+len(diagonal))
    for i, (diagonal, external) in enumerate(blocks):
        for j, entry in enumerate(diagonal):
            row = entry << starts[i], sum(1 << (starts[k]+l) for k, l in external[j])
            check((row[0] | row[1]).bit_count() == d, (d, i, j))
            rows.append(row)
    for a, b in rows:
        for j in range(len(cols)):
            cols[j] += ((a | b) >> j) & 1
    check(set(cols) == {d}, d)
    # One length-two path contributes zero, one, or two crossings.
    weights = [0]*5
    total = 0
    for (a, b), (c, f) in product(rows, repeat=2):
        p = (a & c).bit_count()
        q = (a & f).bit_count()+(b & c).bit_count()
        r = (b & f).bit_count()
        weights[0] += p*p
        weights[1] += 2*p*q
        weights[2] += q*q+2*p*r
        weights[3] += 2*q*r
        weights[4] += r*r
        total += ((a | b) & (c | f)).bit_count()**2
    check(sum(weights) == total and weights[1] == 0, d)
    return total, weights


def graph(d, groups, tail, holes):
    # Three labels of deficit one and cyclic crossings, or just two
    # deficient labels with a full third unit. Include an optional switch.
    sizes = [d-1, d-1, d-1 if tail else d]
    blocks = [([(1 << n)-1]*n, [set() for _ in range(n)]) for n in sizes]
    for i in range(groups):
        for j in range(d-1):
            blocks[i][1][j].add(((i+1) % groups, j))
    if holes:
        for i in (0, 2):
            blocks[i][0][0] -= 2
            blocks[i][1][0].add((2-i, 1))
    return blocks


def test_walks():
    count = 0
    totals = [0]*5
    for d, tail, holes in product((*range(5, 25), 300), (False, True), (False, True)):
        n = 3 if tail else 2
        blocks = graph(d, n, tail, holes)
        T, counts = profile(blocks, d)
        totals = [x+y for x, y in zip(totals, counts, strict=True)]
        # Direct evaluation of Section 3 in ordinary integer counts.
        P = 3*d**4-4*n*d**3+12*n*d*d-12*n*d+3*n
        P -= 4*sum(1 for i in range(n) for row in blocks[i][1] for k, _ in row if k < n)
        check(T <= P+counts[3]+counts[4]-Q(18, 10)*2*holes*d*d, (d, tail, holes))
        if d == 300:
            # Two-label candidate with offsets (1,n-1) and (n-1,1).
            # Each crossing square is regular with cyclic diagonals.
            def regular_trace(side, k):
                seq = [sum(1 << ((i+j) % side) for j in range(k)) for i in range(side)]
                return sum((x & y).bit_count()**2 for x in seq for y in seq)
            new = (2*d**4+(d-n)**4-1-(n-1)**4
                   + regular_trace(d-1, n-1)+regular_trace(d-n+1, 1))
            check(new > T if tail or holes else new == T, (d, tail, holes, new, T))
        if not tail and not holes:
            check(T == P+counts[4], (d, counts))
        count += 1
    check(all(totals[i] > 0 for i in (0, 2, 3, 4)), totals)
    print("Walk profiles:", count, "at crossing counts 0, 2, 3, 4")


if __name__ == "__main__":
    constants()
    controls()
    test_walks()

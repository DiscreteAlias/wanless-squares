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
    u = Q(1, 500)
    alpha, H = Q('1.1')*u, 18*u*u
    check(1-Q('.10')/Q('.72')-30*u > Q('.8'), "row mass")
    check(30+3/(Q('.72')*(1-30*u)) < 35, "partition")
    check(4/(2-Q('8.4')*35*u) < Q('2.84'), "first pass")
    check(4/(2-Q('8.4')*Q('2.84')*u) < Q('2.06'), "second pass")
    a, b = Q('2.1')*u, Q('1.1')*u
    loss = 4*(1-a)**2-2*(1+a)*(1+4*a)-4*a-4*(1+a)*a-(9+8*a)*b
    check(loss > Q('1.8'), loss)
    check(324*alpha*alpha < Q('.90')*u, "tail gain")
    check(42*u+1008*alpha*alpha+40*alpha+20*H < Q('1.8'), "hole gain")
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
    for d, tail, holes in product(range(5, 25), (False, True), (False, True)):
        n = 3 if tail else 2
        blocks = graph(d, n, tail, holes)
        T, counts = profile(blocks, d)
        totals = [x+y for x, y in zip(totals, counts, strict=True)]
        # Direct evaluation of Section 3 in ordinary integer counts.
        P = 3*d**4-4*n*d**3+12*n*d*d-12*n*d+3*n
        P -= 4*sum(1 for i in range(n) for row in blocks[i][1] for k, _ in row if k < n)
        check(T <= P+counts[3]+counts[4]-Q(18, 10)*2*holes*d*d, (d, tail, holes))
        if not tail and not holes:
            check(T == P+counts[4], (d, counts))
        count += 1
    check(all(totals[i] > 0 for i in (0, 2, 3, 4)), totals)
    print("Walk profiles:", count, "at crossing counts 0, 2, 3, 4")


if __name__ == "__main__":
    constants()
    controls()
    test_walks()

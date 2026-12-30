"""Check the supplier charge by direct four-walk counts."""
from itertools import combinations, product
from collections import Counter


def parts(n, least=2):
    if not n:
        yield ()
    for i in range(least, n+1):
        for p in parts(n-i, i):
            yield (i,)+p


def cycles(p):
    rows = []
    for n in p:
        j = len(rows)
        for i in range(n):
            rows.append((1 << (j+i)) | (1 << (j+(i+1) % n)))
    return rows


def transpose(rows):
    return [sum((x >> j & 1) << i for i, x in enumerate(rows))
            for j in range(len(rows))]


def trace(rows):
    return sum((x & y).bit_count()**2 for x in rows for y in rows)


def side(rows, source, inside, d, m):
    tail = ((1 << len(rows))-1) ^ inside
    out = {i: (rows[i] & tail).bit_count() for i in source}
    U = sum(x*x for x in out.values())
    E = sum(x*max(0, x-m) for x in out.values())
    W = L = R = 0
    suppliers = []
    for z in range(len(rows)):
        if (inside >> z) & 1:
            continue
        block = [i for i in source if (rows[i] >> z) & 1]
        W += len(block)**2
        R += sum(out[i]*len(block) for i in block)
        L += sum(d-(rows[i] & rows[j] & inside).bit_count()
                 for i in block for j in block)
        suppliers.append(sum(1 << i for i in block))
    return sum(out.values()), (U, E, W, L, R), suppliers


def splits(suppliers, first):
    return sum(2*(x & first).bit_count()*(x & ~first).bit_count()
               for x in suppliers)


def test(rows, d, m, cuts, counts):
    tr = transpose(rows)
    n = len(rows)
    total = trace(rows)
    for A, B in cuts:
        src = [i for i in range(n) if A >> i & 1]
        dst = [i for i in range(n) if B >> i & 1]
        c, x, out = side(rows, src, B, d, m)
        b, y, inc = side(tr, dst, A, d, m)
        assert b == c
        u, excess, w, loss, product_sum = (a+b for a, b in zip(x, y))
        assert loss >= product_sum
        diff = total-trace([rows[i] & B for i in src])-trace(
            [row & ~B for i, row in enumerate(rows) if not (A >> i & 1)])
        bound = 4*c*c + 2*d*(u+w)-2*m*excess-2*loss-product_sum
        assert diff <= bound
        counts["cuts"] += 1
        counts["positive"] += loss > 0
        counts["equality"] += diff == bound and c > 0
        for I in combinations(src, d):
            first = sum(1 << i for i in I)
            left = splits(out, first)
            for J in combinations(dst, d):
                second = sum(1 << i for i in J)
                cross = sum((rows[i] & (B ^ second if i in I else second)).bit_count()
                            for i in src)
                separated = left+splits(inc, second)
                naive = d*separated
                assert loss >= naive-4*c*cross
                counts["groupings"] += 1
                counts["strict"] += naive > 4*c*cross
                counts["overcharge"] += naive > loss
                counts["false"] += diff > bound+2*loss-2*naive


def shifted(d):
    # Two complete components and the complement of a matching. Exchange
    # one column of the first component with one column in the last.
    n = 3*d+1
    mask = (1 << d)-1
    r = [mask]*d + [mask << d]*d + [
        (((1 << (d+1))-1) ^ (1 << i)) << (2*d) for i in range(d+1)]
    for i in range(n):
        if (r[i] ^ (r[i] >> (2*d))) & 1:
            r[i] ^= 1 | (1 << (2*d))
    half = (1 << (d//2))-1
    first = half | (half << d)
    A = (1 << (2*d))-1
    src = range(2*d)
    tr = transpose(r)
    c, x, out = side(r, src, A, d, 1)
    b, y, inc = side(tr, src, A, d, 1)
    assert c == b == d
    u, excess, w, loss, product_sum = (a+b for a,b in zip(x,y))
    naive = d*(splits(out, first)+splits(inc, first))
    cross = sum((r[i] & (A ^ first if first >> i & 1 else first)).bit_count()
                for i in src)
    diff = trace(r)-trace([r[i] & A for i in src])-trace([row & ~A for row in r[2*d:]])
    bound = 4*c*c + 2*d*(u+w)-2*excess-2*loss-product_sum
    assert (c, diff, bound, loss, naive, cross) == (12, 6360, 6936, 288, 864, 138)
    assert loss >= naive-4*c*cross
    assert bound+2*loss-2*naive == 5784 < diff <= bound
    print("Shifted cut", diff, "upper bound", bound, "without correction", 5784)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions")
    counts = Counter()
    masks = [sum(1 << i for i in a) for a in combinations(range(7), 4)]
    for p in parts(7):
        test(cycles(p), 2, 1, product(masks, repeat=2), counts)
    assert counts == Counter(cuts=4900, positive=4898, equality=8,
                             groupings=176400, strict=6840)
    print(dict(counts))
    shifted(12)


if __name__ == "__main__":
    main()

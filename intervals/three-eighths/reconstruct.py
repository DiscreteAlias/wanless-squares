"""Check the 3/8 separator and one extension by exact labeled probabilities.

Run with Python 3.11+. Supply a path to override ../five-sevenths/relaxation.json.
Add --exact to show unrounded fractions. No other repository modules are used.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from json import loads
from pathlib import Path


def require(ok, label):
    if not ok:
        raise ValueError(label)


def bit(i, j):
    return 1 << (i - 1 + 4 * (j - 1))


def box(r, c):
    return sum(bit(i, j) for i in range(1, r + 1) for j in range(1, c + 1))


def classes(r, c, marked_rows=0, marked_cols=0):
    """Flood fill with adjacent swaps preserving a marked set on each shore."""
    mask = box(r, c)
    moves = [(1, mask & (0x11111 << (i - 1))) for i in range(1, r) if i != marked_rows]
    moves += [(4, mask & (15 << (4 * (j - 1)))) for j in range(1, c) if j != marked_cols]
    index = [None] * (16 ** c)
    reps = []
    for start in range(len(index)):
        if start & ~mask or index[start] is not None:
            continue
        index[start] = len(reps)
        queue = [start]
        for k in queue:
            for step, low in moves:
                diff = (k ^ (k >> step)) & low
                nxt = k ^ diff ^ (diff << step)
                if index[nxt] is None:
                    index[nxt] = len(reps)
                    queue.append(nxt)
        reps.append(start)
    return reps, index


def audit(z, exact):
    require(type(z) is list and len(z) == 1053 and
            all(type(x) is int and x > 0 for x in z), "positive integer weights")
    # The first mask reached in numerical order is the least column tuple
    # read from high nibble to low. Thus index starts in the witness order.
    reps, index = classes(4, 5)
    require(len(reps) == len(z), "orbit count")
    mass = [z[i] for i in index]
    # Last two independently sampled columns have words x and y.
    def idx(x, y):
        return index[7 + (11 << 4) + (15 << 8) + (x << 12) + (y << 16)]
    triple = idx(13, 13), idx(6, 6), idx(13, 6)
    require(triple == (1045, 929, 1022), "conditional column orbits")
    delta = z[1045] + z[929] - 2*z[1022]
    require(delta < 0, "conditional column test")
    del index
    total = sum(mass)

    def group(r, c, score):
        # Retain every labeled old event. Sum out all other cells.
        mask = box(r, c)
        table = {}
        for k, w in enumerate(mass):
            old = k & mask
            table[old] = table.get(old, 0) + score(k) * w
        require(len(table) == 2**(r*c), "old event count")
        return table

    def report(label, x, scale=12):
        print(f"{label} floor(x*10^{scale}) = {x * 10**scale // 1}")
        if exact:
            print(" ", x)

    def degree(r, c, a, b=0):
        def score(k):
            return (-3 if k & a else 8) * ((-3 if k & b else 8) if b else 1)
        return group(r, c, score)

    n, e = Q(11, 8), Q(117, 20000)
    p, a = 1/n, n - 1
    base = 1 + 2*a**4 + (1-2*a)**4 + (3*a-1)**4 + (2-5*a)**4
    target = base - 2*e**2 - 8*e**3/3
    require(base == Q(1069, 1024) and target == Q("1.043876333629"), "targets")
    print(f"{len(reps)} orbits, {len(mass)} labels")
    specs = [(4, 4, 1, 0, bit(1, 5), 0),
             (4, 3, 1, 0, bit(1, 4), bit(1, 5)),
             (4, 3, 2, 0, bit(1, 4), bit(2, 5)),
             (3, 5, 0, 1, bit(4, 1), 0),
             (3, 4, 1, 1, bit(4, 1), bit(1, 5))]
    counts, means = [], []
    for r, c, i, j, u, v in specs:
        counts.append(len(classes(r, c, i, j)[0]))
        means.append(Q(min(degree(r, c, u, v).values()), total * (121 if v else 11)))
    # The witness indexing marks each different column word of a 3x5
    # representative, even when a row symmetry interchanges two such words.
    entries = sum(len({(x >> (4*j)) & 15 for j in range(5)}) for x in classes(3, 5)[0])
    require(counts == [905, 220, 291, 562, 536] and entries == 624, "degree counts")
    require(sum(counts) - counts[3] + entries == 2576 and min(means) > 0, "degrees")
    print(f"2576 degree entries, {sum(counts)} symmetry classes")
    report("minimum degree mean", min(means), 18)

    s = group(4, 4, lambda k: 1)
    _, tags = classes(4, 4)
    pairs = set()
    for k in s:
        t = sum(bit(j, i) for i in range(1, 5) for j in range(1, 5) if k & bit(i, j))
        require(s[k] == s[t], "transpose identity")
        if tags[k] < tags[t]:
            pairs.add((tags[k], tags[t]))
    edge = p - e*p*p
    edge11 = Q(sum(w for k, w in s.items() if k & bit(1, 1)), total)
    square11 = box(2, 2)
    f = n**4 * sum(w for k, w in s.items() if k & square11 == square11) / total
    fresh = bit(4, 5)
    s = group(3, 4, lambda k: edge.numerator - edge.denominator * bool(k & fresh))
    require(len(pairs) == 125 and len(classes(3, 4)[0]) == 87, "identity counts")
    require(edge11 == edge == Q(54766, 75625) and not any(s.values()), "fresh edge identities")
    print(f"125 transpose and 87 conditional + 1 unconditional edge identities, edge {edge}")
    path = bit(1, 5) | bit(4, 5) | bit(4, 1)
    kernel = group(3, 4, lambda k: 64 - 121 * (k & path == path))
    require(min(kernel.values()) > 0, "kernel at cap one")
    report("minimum kernel mean", Q(min(kernel.values()), 121*total), 18)

    square = bit(3, 4) | bit(3, 5) | bit(4, 4) | bit(4, 5)
    hits = group(2, 3, lambda k: k & square == square)
    old = group(2, 3, lambda k: 1)
    cond = {k: n**4 * hits[k] / old[k] for k in old}
    mean = n**4 * sum(hits.values()) / total
    require(mean == f, "exchangeable square means")
    require(len(classes(2, 3)[0]) == 13 and mean > base + Q("0.00003")
            and min(cond.values()) > base + Q("0.00001"), "square bounds")
    for name, value, expected in (("E F", mean, 1043979075195),
                                  ("least b_J", min(cond.values()), 1043955331858),
                                  ("all-zero b_J", cond[0], 1043991510153)):
        require(value * 10**12 // 1 == expected, name)
        report(name, value)
    report("E F minus B0", mean-base, 18)
    report("least b_J minus B0", min(cond.values())-base, 18)

    report("conditional column square", Q(delta, total), 18)

    # Additional tests, outside the indexed family. Rows 3 and 4 are fresh.
    one = degree(2, 5, bit(3, 1), bit(4, 1))
    two = degree(2, 5, bit(3, 1), bit(4, 2))
    require(len(classes(2, 5, 0, 1)[0]) == 79 and min(one.values()) > 0, "same column")
    reps, tags = classes(2, 5, 0, 2)
    bad = [k for k, v in two.items() if v < 0]
    require(len(reps) == 112 and len(bad) == 374 and len({tags[k] for k in bad}) == 31,
            "distinct columns")
    event = sum(bit(1, j) for j in (1, 3, 4, 5)) | bit(2, 1)
    require(two[event] == min(two.values()) < 0, "additional test")
    print("extra 2x5 tests fail in 0/79 same-column and 31/112 distinct-column classes")
    print(f"{len(bad)}/{len(two)} labeled events fail with fresh D31,D42")
    report("rows 10111,10000 with fresh D31,D42", Q(two[event], 121*total), 18)
    mask = box(1, 5) | box(2, 2)
    partial = sum(v for k, v in two.items() if k & mask == box(2, 1))
    require(partial < 0, "seven-cell event")
    report("rows 10000,10*** with fresh D31,D42", Q(partial, 121*total), 18)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parents[1] / "five-sevenths" / "relaxation.json"
    parser.add_argument("witness", type=Path, nargs="?", default=default)
    parser.add_argument("--exact", action="store_true")
    args = parser.parse_args()
    data = args.witness.read_bytes()
    print("witness SHA-256", sha256(data).hexdigest())
    audit(loads(data), args.exact)

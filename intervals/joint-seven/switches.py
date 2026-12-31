"""Three constructed repairs at v = 7/10. Count raw walks on finite grids."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")

build = run_path(str(Path(__file__).with_name("endpoint.py")))["build"]


def winner(d):
    # Degree 7d/10, with the complete component placed last.
    p = 7*d//10
    out = [set(j for j in range(d) if not (row >> j & 1)) for row in build(d, d-p)]
    return out+[set(range(d, d+p)) for _ in range(p)]


def erase(M, i, j):
    M[i].remove(j)


def add(M, i, j):
    assert j not in M[i]
    M[i].add(j)


def excess(M, p):
    f = [len(row)-p for row in M]
    g = [sum(j in row for row in M)-p for j in range(len(M))]
    assert min(f+g) >= 0 and sum(f) == sum(g)
    return f, g, sum(f), sum(x*x for x in f+g)


def T(M):
    return sum(len(row & other)**2 for row in M for other in M)


def K(M, i, j):
    return sum(len(row & M[i]) for row in M if j in row)


def eligible(M, p, rows, cols):
    f, g, _, _ = excess(M, p)
    for i, x in enumerate(f):
        if not x:
            continue
        for j, y in enumerate(g):
            if not y:
                continue
            assert j not in M[i]
            for k, row in enumerate(M):
                if j in row and k not in rows:
                    for l in M[i]-row-cols:
                        yield i, j, k, l


def edit(M, step):
    i, j, k, l = step
    erase(M, i, l)
    erase(M, k, j)
    add(M, k, l)


def run(label, d, M, direct, restricted, tail):
    p = 7*d//10
    base = T(winner(d))
    original = T(M)
    f, g, c, W = excess(M, p)
    assert 0 < 1000*c <= d*d and d <= 100
    product = sum(f[i]*g[j] for i, row in enumerate(M) for j in row)
    for i, j in direct:
        f, g, _, _ = excess(M, p)
        assert f[i] and g[j]
        erase(M, i, j)
    first, r = T(M), len(restricted)
    f, g, b, before = excess(M, p)
    assert all(not f[i]*g[j] for i, row in enumerate(M) for j in row)
    initial = [row.copy() for row in M]
    rows, cols = set(), set()
    cost = saving = 0
    for step in restricted:
        assert step in eligible(M, p, rows, cols)
        i, j, k, l = step
        rows.add(k)
        cols.add(l)
        cost += K(initial, i, l)+K(initial, k, j)
        saving += K(initial, k, l)
        edit(M, step)
    _, _, h, after = excess(M, p)
    assert h == len(tail) == b-r and not any(eligible(M, p, rows, cols))
    a = Q(100*c, d*d)
    assert after <= 2*a*h*d
    gram = Q(T(M)-first, 4)+cost-saving
    assert gram >= Q(p*p, 2*(p+d))*(Q(before, 2)-after)-Q(p*r, p+d)**2/2
    for step in tail:
        assert step in eligible(M, p, set(), set())
        i, j, k, l = step
        assert k not in rows and l in cols
        assert K(M, i, l)+K(M, k, j)-K(M, k, l) <= p*(p+a*d)+b
        edit(M, step)
    assert excess(M, p)[2] == 0
    delta = Q(base-T(M), 4)
    sigma = Q(".17")*d*d
    assert delta+saving+(p*(p-a*d)-Q(".30")*a*d*d)*h >= sigma*b
    bound = (2*p*p-sigma)*c+Q("2.09")*c*c+product-Q(".065")*d*W
    assert Q(original-base, 4) <= bound
    assert base == 4967*(d//10)**4
    expected = {"exhaustion": (518, 27244), "marked": (839, 8322), "within": (359, 0)}
    assert (4*gram, delta) == expected[label]
    if label == "exhaustion":
        assert after == 2 and h == 1 and delta >= sigma*c
    else:
        off = sum((i < d) != (j < d) for i, row in enumerate(M) for j in row)
        marked = sum((k < d) != (l < d) for _, _, k, l in restricted)
        assert (off, marked) == ((2, 1) if label == "marked" else (0, 0))
        assert delta < sigma*c and delta >= sigma*marked+Q(46, 1400)*d*d*(off-marked)
        if label == "within":
            assert delta == 0 and saving >= sigma
    print(label, "edits", (c-b, r, h), "residual squares", after,
          "Gram credit", gram, "quarter shortfall", delta)


def main():
    # The 41 light rows and columns span a full rectangle after two switches.
    M = [{(i+j) % 60 for j in range(42)} for i in range(60)]
    M += [set(range(61, 102))]+[set(range(60, 102)) for _ in range(41)]
    steps = []
    for i in (0, 1):
        j, k, l, col, row = (z+i for z in (43, 4, 2, 45, 44))
        erase(M, k, col)
        add(M, i, col)
        erase(M, row, l)
        add(M, row, j)
        add(M, k, 60)
        add(M, 60, l)
        steps.append((i, j, k, l))
    run("exhaustion", 60, M, [], steps, [(60, 60, 61, 2)])

    # One cross-block switch in the final square. Reverse an insertion
    # and put nine direct deletions on the same excessive row.
    M = winner(100)
    erase(M, 0, 30)
    add(M, 0, 100)
    add(M, 30, 30)
    direct = [(30, j) for j in range(31, 40)]
    for i, j in direct:
        add(M, i, j)
    run("marked", 100, M, direct, [(30, 100, 100, 30)], [])

    M = winner(100)
    erase(M, 60, 60)
    add(M, 70, 60)
    add(M, 60, 80)
    run("within", 100, M, [], [(70, 80, 60, 60)], [])


if __name__ == "__main__":
    main()

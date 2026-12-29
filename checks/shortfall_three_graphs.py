"""Graph controls for three below a multiple, independent of the trace bounds."""
from collections import Counter
from component_deficit import check, exhaust

if not __debug__:
    raise RuntimeError("Enable assertions")


def full(k):
    return (1 << k)-1


def recursive(n, degree):
    # Build by the Euclidean recursion, without using the claimed formula.
    if n == degree:
        return [full(n)]*n
    if n >= 2*degree:
        return recursive(n-degree, degree) + [full(degree) << (n-degree)]*degree
    return [full(n) ^ x for x in recursive(n, n-degree)]


def recurrence(n, k):
    # Evaluate Section 1 literally. The square of side k inside the
    # complemented block has degree a, the remainder of n modulo k.
    count, a = divmod(n, k)
    copies = count - int(a != 0)
    rows = [full(k) << (i*k) for i in range(copies) for _ in range(k)]
    trace = count*k**4
    if a:
        inside, smaller = recurrence(k, a)
        joined = [full(a)]*a + [r << a for r in inside]
        assert all(r.bit_count() == a for r in joined)
        rows.extend((full(k+a) ^ r) << (copies*k) for r in joined)
        trace += smaller
    return rows, trace


def check_recurrence():
    tests = 0
    for n in range(1, 25):
        for k in range(1, n+1):
            rows, trace = recurrence(n, k)
            assert len(rows) == n
            assert all(r <= full(n) and r.bit_count() == k for r in rows)
            assert all(sum((r >> j) & 1 for r in rows) == k for j in range(n))
            assert sum((r & t).bit_count()**2 for r in rows for t in rows) == trace
            tests += 1
    print("Recurrence and both degree sequences", tests)


def form(rows, d, q):
    # Recover the construction from an arbitrary regular input.
    cols = full(len(rows))
    for degree in [d]*(q-1) + [d-3]:
        if degree != d:
            rows = [cols ^ x for x in rows]
        block = next((x for x, n in Counter(rows).items() if n == degree), None)
        if block is None:
            return False
        assert block.bit_count() == degree
        rows = [x for x in rows if x != block]
        cols ^= block

    cubic = [cols ^ x for x in rows]
    assert len(cubic) == cols.bit_count() == d and all(x.bit_count() == 3 for x in cubic)
    triples = {x for x, n in Counter(cubic).items() if n == 3}
    for x in triples:
        cols ^= x
    tail = [x for x in cubic if x not in triples]
    if len(tail) != (0, 4, 5)[d % 3]:
        return False
    if len(tail) == 5:
        # One pair of twins in the degree-two complement leaves a six-cycle.
        return 2 in Counter(cols ^ x for x in tail).values()
    return True


def target(d, q):
    n = (q+1)*d-3
    trace = q*d**4+(d-3)**4+27*(d-3)-(0, 24, 36)[d % 3]
    four = trace-n*d*(2*d-1)
    assert four % 4 == 0
    return four//4


def run():
    check_recurrence()
    builds = 0
    for d in range(4, 67):
        for q in (1, 2):
            rows = recursive((q+1)*d-3, d)
            count, squares, _ = check(rows, d)
            assert count == q and squares == target(d, q) and form(rows, d, q)
            builds += 1
    print("Direct constructions", builds)

    for d in (4, 5, 6):
        winners = 0
        goal = target(d, 1)

        def audit(rows, degree, count, squares):
            nonlocal winners
            assert squares <= goal
            assert (squares == goal) == form(rows, degree, 1)
            if squares == goal:
                assert count == 1
                winners += 1

        tests, _ = exhaust(2*d-3, d, audit)
        assert winners > 0
        print("Side", 2*d-3, "degree", d, "representatives", tests, "attaining", winners)


if __name__ == "__main__":
    run()

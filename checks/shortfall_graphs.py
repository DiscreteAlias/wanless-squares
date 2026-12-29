"""Graph-level controls for shortfall two. Independent of the scalar programs."""
from collections import Counter
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Enable assertions")

source = run_path(str(Path(__file__).with_name("component_deficit.py")))


def full(k):
    return (1 << k) - 1


def proposed(d, q):
    # First construct the degree-two graph on d vertices per shore.
    p = [3 << (2*i) for i in range((d-3*(d % 2))//2) for _ in range(2)]
    if d % 2:
        p.extend(v << (d-3) for v in (3, 5, 6))
    m = d-2
    inner = [full(d) ^ x for x in p] + [full(m) << d]*m
    result = [full(d+m) ^ x for x in inner]
    for i in range(q-1):
        result.extend([full(d) << (d+m+i*d)]*d)
    return result


def form(rows, d, q):
    # Peel components in reverse construction order without canonical labels.
    cols = full(len(rows))
    for degree in [d]*(q-1) + [d-2]:
        if degree != d:
            rows = [cols ^ x for x in rows]
        block = next((x for x, n in Counter(rows).items() if n == degree), None)
        if block is None:
            return False
        assert block.bit_count() == degree
        rows = [x for x in rows if x != block]
        cols ^= block
    p = [cols ^ x for x in rows]
    assert len(p) == cols.bit_count() == d and all(x.bit_count() == 2 for x in p)
    # Each pair of twins is a K22. Three remaining lines must form a six-cycle.
    return sum(n == 2 for n in Counter(p).values()) == (d-3*(d % 2))//2


def target(d, q):
    n = (q+1)*d-2
    four = q*d**4+(d-2)**4+8*d-16-6*(d % 2)-n*d*(2*d-1)
    assert four % 4 == 0
    return four//4


def run():
    builds = 0
    for d in [*range(3, 42), 198, 199, 200, 201]:
        for q in (1, 2, 5, 6):
            rows = proposed(d, q)
            count, squares, _ = source["check"](rows, d)
            assert count == q and squares == target(d, q) and form(rows, d, q)
            builds += 1
    print("Direct constructions", builds)
    for d, q in [(3, 1), (3, 2), (4, 1), (5, 1)]:
        winners = 0
        goal = target(d, q)

        def audit(rows, degree, count, squares):
            nonlocal winners
            assert squares <= goal
            assert (squares == goal) == form(rows, degree, q)
            if squares == goal:
                assert count == q
                winners += 1

        n = (q+1)*d-2
        tests, _ = source["exhaust"](n, d, audit)
        assert winners > 0
        print("Side", n, "degree", d, "representatives", tests, "attaining", winners)


if __name__ == "__main__":
    run()

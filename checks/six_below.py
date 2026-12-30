"""Verify the schedules and construction data of the six-below comparison."""
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
controls = runpy.run_path(str(ROOT / "multi_controls.py"))
construct, trace = controls["construction"], controls["trace"]


def F(n, d):
    return (n//d)*d**4 + F(d, n % d) if d else 0


def schedules():
    expanded = set()
    rows = (ROOT / "six-below.txt").read_text().splitlines()
    assert len(rows) == 273
    for row in rows:
        fields = row.split()
        assert len(fields) == 14
        d, s, start = map(int, fields[:3])
        stop = int(fields[10])
        assert 2 <= start <= stop
        for q in range(start, stop+1):
            p = (d, d-s, q)
            assert p not in expanded
            expanded.add(p)
    outer = {(d, d-6, q) for d in range(7, 22*6) if 3*(d-6) > d
             for q in range(2, 4*6-1)}
    other = {(d, r, q) for d in range(1, 17) for r in range(1, d)
             if 3*r > d and d-r > 6 for q in range(2, d)}
    inner = {(d, 6, 2) for d in range(7, 18) if d-6 > 5}
    assert expanded == outer | other | inner and len(expanded) == 2735
    assert inner - (outer | other) == {(17, 6, 2)}
    print("schedules", len(rows), "distinct inputs", len(expanded))


def check(n, d):
    M = construct(n, d)
    assert len(M) == n and all(a >> n == 0 and a.bit_count() == d for a in M)
    assert all(sum((a >> j) & 1 for a in M) == d for j in range(n))
    q, r = divmod(n, d)
    assert sum(M.count(a) == d for a in M) == d*(q-int(r != 0))
    assert trace(M) == F(n, d)


def examples():
    small = outer = 0
    for d in range(1, 17):
        for n in range(d, 5*d):
            check(n, d)
            small += 1
    for d in range(7, 56):
        for q in (1, 2, 4):
            n = q*d + d-6
            check(n, d)
            assert F(n, d) == (q*d**4 + (d-6)**4 + 1296*(d//6-1)
                               + (0, 6, 48, 162, 288, 630)[d % 6])
            outer += 1
    print("constructions", small, outer)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    schedules()
    examples()

"""A standalone last-deletion quarter check for the shortfall-five/six schedules.

Run with python3 quarter_audit.py. No project code or result tables are read.
This certifies only the quarter hypothesis, the exceptional repairs and schedule
arithmetic. It assumes the signed removal lemma on its stated domain.
"""


def trace(n, d):
    total = 0
    while d:
        q, r = divmod(n, d)
        total += q * d**4
        n, d = d, r
    return total


def schedule(s):
    """Each row is (degree, remainder, maximum quotient), starting at 2."""
    for d in range(s + 1, 22 * s):
        if 3 * (d - s) > d:
            yield d, d - s, 4 * s - 2
    if s == 5:
        for d in range(10, 15):
            yield d, 5, 2
    else:
        for d in range(1, 17):
            for r in range(1, d):
                if 3 * r > d and d - r > 6:
                    yield d, r, d - 1
        yield 17, 6, 2


def first(d, t):
    """Regular crossing count. No prices, moment, or whole-line substitutions."""
    def edge(a, b):
        gmax = min(t + 1 - a, d - b)
        return max((2 * d - 3 * a) * g for g in range(1, gmax + 1))

    score = max(
        4 * d * (a + b) - 7 * a * b + edge(a, b) + edge(b, a)
        for a in range(1, min(d, t + 1))
        for b in range(1, min(d, t + 2 - a))
    )
    return t * (-4 * d**2 + 6 * t + score)


def later(d, t, h):
    """Subregular crossing count from p+g <= t+1 and pg >= p+g-1."""
    return (-4 * d**2 * t + 2 * t**2
            + (2 * t + h) * (2 * d * (t + 1) - 3 * t) + (t + h)**2)


def removal(d, t, h):
    assert 4 * t <= d**2
    if h < 0:
        return 2 * (d**2 - t) * h
    return (2 * d**2 + 4 * t) * t * h // d**2


def check(d, m):
    A = d**2
    w = A // 4 + 1
    rate = A - w
    D = m * d**3 - trace(d, m)
    assert D == m * d**3 - m**4 - (trace(d, d - m) - (d - m)**4)
    n = (d + m) * d
    T = D // (n + A)
    # Before the last step S <= rate*c implies t <= T by the kernel.
    # Both signed bounds imply E <= rate*h, including h < 0.
    assert 0 <= D < w * (n + A) and 4 * T < A
    assert (2 * A + 4 * T) * T <= A * rate <= 2 * (A - T) * A

    budget = D - w * n
    if budget < 0:
        return
    for c in range(2, T + 1):
        S = min(first(d, c), removal(d, c, c))
        left = budget - (rate * c - S)
        if left < 0:
            continue
        # A second preterminal deletion cannot fit in the remaining budget.
        cost = min(
            rate * h - min(later(d, t, h), removal(d, t, h))
            for t in range(2, T + 1)
            for h in range(max(-t, t - 2 * c), t + 1)
        )
        assert cost > left and c <= d
        # Thus Q=2. The remaining matrix has side d+m and deficiency c.
        U = (D + S - A * c) // (n - c)
        for e in range(w, U + 1):
            gain = c * (4 * (d - c) + 1 - 4 * max(0, (d - 1)**2 - e + 2 * (c - 1)))
            assert gain > S
            yield d, m, c, left, cost, e, gain - S


def main():
    rows = []
    corrections = {5: (0, 5, 34, 99, 260), 6: (0, 6, 48, 162, 288, 630)}
    for s in (5, 6):
        assert tuple(trace(s, i) for i in range(s)) == corrections[s]
        cases = list(schedule(s))
        triples = [(d, m, q) for d, m, end in cases for q in range(2, end + 1)]
        seen = set(triples)
        assert (len(triples), len(seen)) == {5: (1739, 1738), 6: (2735, 2735)}[s]
        assert all((d, s, 2) in seen for d in range(2 * s, 3 * s))
        if s == 6:
            assert all(3 * r <= d or d - r <= s or (d, r, q) in seen
                       for d in range(1, 17) for r in range(1, d) for q in range(2, d))
        print(f"shortfall {s}: {len(triples)} cases, {len(seen)} distinct triples")
        for d, m in sorted({(d, m) for d, m, _ in triples}):
            rows.extend(check(d, m))

    assert [(d, e) for d, _, _, _, _, e, _ in rows] == [
        (15, 57), (16, 65), (16, 66), (17, 73), (17, 74)]
    print("d m c budget_left second_cost e repair_margin")
    for row in rows:
        print(*row)
    print("All above-quarter final counts excluded.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are active.")
    main()

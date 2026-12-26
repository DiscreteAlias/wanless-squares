"""Exhaust the first positive endpoint, n=7 and d=3, by row multisets."""
from collections import Counter
from itertools import combinations
from math import comb, factorial, prod


def census():
    # Fix the first row by column symmetry. The remaining six rows, read
    # in nondecreasing mask order, visit each multiset exactly once.
    n, d = 7, 3
    masks = sorted(sum(1 << j for j in cols)
                   for cols in combinations(range(n), d))
    first = masks[0]
    rows = [first]
    need = [d - ((first >> j) & 1) for j in range(n)]
    by_squares = Counter()
    containing_block = Counter()
    multisets = 0

    def visit(start, squares):
        nonlocal multisets
        left = n - len(rows)
        if left == 0:
            assert all(x == 0 for x in need)
            multisets += 1
            # The first row stays distinguished, even when it is repeated.
            repeats = Counter(rows[1:])
            ways = len(masks) * factorial(n - 1) // prod(
                factorial(v) for v in repeats.values())
            by_squares[squares] += ways
            # Three identical rows saturate all three of their columns.
            if max(Counter(rows).values()) == d:
                containing_block[squares] += ways
            return

        # A column still missing 'left' incidences must be in every new row.
        required = sum(1 << j for j, v in enumerate(need) if v == left)
        full = sum(1 << j for j, v in enumerate(need) if v == 0)
        for index in range(start, len(masks)):
            row = masks[index]
            if row & full or row & required != required:
                continue
            gain = sum(comb((row & old).bit_count(), 2) for old in rows)
            rows.append(row)
            for j in range(n):
                need[j] -= (row >> j) & 1
            visit(index, squares + gain)
            for j in range(n):
                need[j] += (row >> j) & 1
            rows.pop()

    visit(0, 0)
    peak = max(by_squares)
    print("Row multisets after fixing row one", multisets)
    print("Labelled matrices", sum(by_squares.values()))
    print("Squares -> labelled matrices", dict(sorted(by_squares.items())))
    print("Maximum squares", peak)
    print("Maximizers with a complete block", containing_block[peak])
    # Separate check of the count by choosing both sides of the block
    # and a permutation of the four missing positions on the complement.
    assert peak == 15
    assert by_squares[peak] == containing_block[peak] == comb(7, 3)**2 * factorial(4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    census()

"""Independent checks for concentration §§2–5 and cut descent.

Use exact fractions for the scalar bounds and integer edge counts for cuts.
The finite tests cover sides 2 through 5. They do not assume optimality.
"""
from fractions import Fraction as Q
from itertools import combinations, product


def require(ok, *details):
    if not ok:
        raise ArithmeticError("cut descent audit failed", *details)


def line_bounds(rho, lo, hi, gamma):
    """Check the charge correction and return tighter reciprocal bounds."""
    t = 2*rho-1
    xi = (gamma-rho)/2
    require(t >= hi)
    for v in (lo, hi):
        # On z >= t, 2z(A_*(z)-z) is convex in v and concave in z.
        # Maximize each endpoint quadratic on [t,1] at its clipped vertex.
        z = max(t, min(1, (1+t+v*v)/(2+2*v)))
        require((z-t)*(1-z)-v*z*(z-v) < 0, v, z)
        # A_* is increasing (slope at least omega-1/2). The other cap
        # uses max(A_1(z)+omega(1-z)) and correction <= rho-sqrt(t).
        peak = 1-v*(1-v)/2
        require(1-v/2 > Q(".5") and peak+xi < gamma)
        require(max(0, peak+rho-gamma)**2 < t)
    w = 1-lo/2
    require(xi+w < gamma)
    # Before clipping at rho the denominators are >= gamma-w and sum
    # to >= gamma. If neither clips, the extrema occur at gamma-w, w.
    # With clipping, one is rho and the other is at least gamma-w.
    a, b = gamma-w, min(rho, w)
    require(0 < a <= b)
    return 1/a+1/b, 1/(a*b)


def fixed_sizes():
    rho, w = Q(".82"), Q(5, 6)
    # Use the smallest gamma for the whole range gamma >= 1 here.
    total, prod = line_bounds(rho, Q(1, 3), Q(".6"), Q(1))
    require((total, prod) == (Q(296, 41), Q(300, 41)))
    factor = (Q("2.17")*rho + (Q("1.04")*rho+w)*total + rho*prod
              + Q("1.1") + Q(".5") + Q("2.5") + 2)
    require(factor < Q("26.053") < 30)
    require(factor*Q("5.5") < 165 and 165*Q(".001") < 1-rho)
    for j in (0, 3):
        require(Q(".035")+(1-rho)*j > factor*Q(".001")*(1+j)**2)
    print("Concentration factor", factor)

    rho, w = Q(".8"), Q(".785")
    total, prod = line_bounds(rho, Q(".43"), Q(".51"), Q("1.03"))
    require((total, prod) == (Q(41200, 7693), Q(40000, 7693)))
    # With j=I/c the gap is concave, so both endpoint tests suffice.
    for j in (Q(0), Q("2.32")):
        error = ((Q("2.17")*rho+Q("1.1"))*(1+j)**2 + j*j/2 + Q("2.5")
                 + (Q("1.04")*rho*(1+j)+w)*(total+2*j/rho)
                 + rho*(prod+j*total/rho+(j/rho)**2))
        gap = Q(".1999")+(1-rho)*j-Q(".006")*error
        require(gap > Q(".0678"), j, gap)
        print("Integer cut near one half", j, "gap", gap)


def moved_size(limit, tau, lo, hi, gamma, cap, price):
    # c+tau*p <= limit. Check both preliminary and full product costs.
    pmax = limit/tau
    vmin = lo-pmax
    w = 1-vmin/2
    L = 1-hi-hi**2
    require(0 < vmin and w*(1+tau) <= gamma)
    require(1-tau <= w <= cap and gamma/2 <= cap < gamma)
    full = w*(1/cap+1/(gamma-cap))
    preliminary = full if price else full/2
    scale = 4*(gamma-L+(preliminary+Q("2.5"))*limit)+price
    require(scale < 1/tau)
    # Hence s <= p + scale*c <= pmax. Bound c^2/s by c for s > 0.
    internal = 1-tau/2
    error = (Q("1.1")*2*pmax + pmax/2 + pmax/internal
             + (full+Q("2.5"))*limit)
    margin = min(1+L-gamma-price/4, 1-internal)
    require(error < margin, tau, error, margin)
    if price:
        require(4*vmin*vmin-pmax > Q(".425"))
        require(Q(".425")*(2*pmax+limit) < price)
    else:
        require(scale < Q("3.32") and pmax == Q(".02"))
        # For a+b=p across 1/2, p^3 <= 4(a^3+b^3) < a/4+3b^2.
        require(4*pmax**2 < Q(1, 4) and 4*pmax < 3)
    print("Move penalty", tau, "error", error, "below", margin)


def regular(n, degree, avoid):
    """Build rows by remaining column capacities, avoiding forbidden edges."""
    choices = []
    for blocked in avoid:
        available = [j for j in range(n) if not (blocked >> j) & 1]
        choices.append([sum(1 << j for j in cols)
                        for cols in combinations(available, degree)])

    def visit(i, left, rows):
        if i == n:
            require(not any(left))
            yield rows
            return
        full = sum((c == 0) << j for j, c in enumerate(left))
        forced = sum((c == n-i) << j for j, c in enumerate(left))
        for row in choices[i]:
            if row & full or (row & forced) != forced:
                continue
            after = tuple(c-((row >> j) & 1) for j, c in enumerate(left))
            yield from visit(i+1, after, rows+(row,))

    yield from visit(0, (degree,)*n, ())


def trace(rows, d):
    # Each unordered pair of rows with k common columns gives binom(k,2)
    # squares. Add the closed walks with a repeated row or column.
    squares = 0
    for a, b in combinations(rows, 2):
        k = (a & b).bit_count()
        squares += k*(k-1)//2
    return 4*squares+len(rows)*d*(2*d-1)


def moves(rows, d):
    n = len(rows)
    cols = tuple(sum(((row >> j) & 1) << i for i, row in enumerate(rows))
                 for j in range(n))

    def crossing(rmask, cmask):
        return sum((row & ~cmask).bit_count()
                   for i, row in enumerate(rows) if (rmask >> i) & 1)

    swaps = paired = shared = 0
    # Every matched cut can be put first by independent permutations.
    for k in range(1, n):
        p = (1 << k)-1
        old = crossing(p, p)
        require(old == sum((row & p).bit_count() for row in rows[k:]))
        for i, j in product(range(k), range(k, n)):
            new = p ^ (1 << i) ^ (1 << j)
            for lines, masks in ((rows, (new, p)), (cols, (p, new))):
                change = d-(lines[i] & ~p).bit_count()-(lines[j] & p).bit_count()
                require(crossing(*masks)-old == change, rows, k, masks)
                swaps += 1
        for side, mask in ((range(k), ~p), (range(k, n), p)):
            for i, j in product(side, repeat=2):
                new = crossing(p ^ (1 << i), p ^ (1 << j))
                edge = (rows[i] >> j) & 1
                change = d-(rows[i] & mask).bit_count()-(cols[j] & mask).bit_count()
                require(new-old == change-edge, rows, k, i, j)
                paired += 1
                shared += edge
    return swaps, paired, shared


def census():
    # For each n, expect (nontrivial matrices, disjoint ordered pairs,
    # least surplus above the adjacent-term lower bound in ordinary trace).
    expected = {2: (2, 2, 9), 3: (12, 24, 10),
                4: (138, 786, 15), 5: (4320, 97920, 20)}
    swaps = paired = shared = 0
    for n, target in expected.items():
        count = pairs = 0
        least = None
        for d in range(1, n):
            for a in regular(n, d, (0,)*n):
                count += 1
                x, y, z = moves(a, d)
                swaps += x
                paired += y
                shared += z
                base = trace(a, d)
                for c in range(1, n-d+1):
                    for b in regular(n, c, a):
                        union = tuple(u | v for u, v in zip(a, b))
                        gap = trace(union, d+c)-base-c**4-4*d*d*c*c
                        require(gap > 0, a, b, gap)
                        least = gap if least is None else min(least, gap)
                        pairs += 1
        require((count, pairs, least) == target, n, count, pairs, least)
        print("Side", n, "matrices", count, "pairs", pairs, "minimum gap", least)
    require((swaps, paired, shared) == (175660, 263188, 131594))
    print("Swaps", swaps, "paired moves", paired, "with common edge", shared)


if __name__ == "__main__":
    fixed_sizes()
    moved_size(Q(".001"), Q(".2"), Q(1, 3), Q(".6"), Q("1.005"), Q(".836"), Q(".02"))
    moved_size(Q(".006"), Q(".3"), Q(".45"), Q(".51"), Q("1.03"), Q(".785"), Q(0))
    census()

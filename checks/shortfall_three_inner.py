"""Independent two-deletion comparison for degree k on side 2k+3."""
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def first(k, c):
    # First-deletion bound of shortfall-two, Section 3. The optional
    # whole-line kernel replacement is unnecessary in this small range.
    values = []
    for t in (0, 2):
        limit = k//2 if t else k-1
        for a, b in product(range(1, limit+1), repeat=2):
            if a+b > c+1:
                continue
            x = min(c+1-a, k-b)
            y = min(c+1-b, k-a, k if t else (k-1)//2)
            for g, l in product(range(1, x+1), range(1, y+1)):
                values.append(-4*k*k+6*c+4*k*(a+b)+(2*t-7)*a*b
                              + (2*k-(3+t)*a)*g + (2*k-(3+t)*b)*l)
    return c*max(values)


def corners(k, cap):
    def line(a):
        p = min(a, 3)
        return max((2*k-4*a+p)*g+2*p*min(3, k-g) for g in range(1, cap+1))

    scores = [[], [], []]
    for a, b in product(range(1, 6), repeat=2):
        for x, y in product((0, 1), repeat=2):
            scores[x+y].append(2*k*(a+b)-3*a*b+x*(line(a)+2*a*b)
                               + y*(line(b)+2*a*b)-4*x*y*a*b)
    return tuple(map(max, scores))


def compare(k):
    correction = (81, 84, 99)[k-6]
    deficit = 3*k**3-81-correction
    bounds = []
    maxima = {}
    gaps = []
    for c in range(1, deficit//((2*k+3)*k)+1):
        score = first(k, c)
        u = (deficit+score-k*k*c)//((k+3)*k-c)
        bounds.append((score, u))
        for e in range(1, u+1):
            cap = k-(e+k-1)//k
            for h in range(3*(k-3)-c, e+1):
                assert h > 0 and k-(h+2)//3 <= 5
                if cap not in maxima:
                    maxima[cap] = corners(k, cap)
                upper = e*(max(maxima[cap])-4*k*k+2*e)+(e+h)**2
                loss = 25 if c+h > 3*(k-3) else 0
                gaps.append(score+upper-loss-correction)
    print("Degree", k, "first scores and hole caps", bounds)
    print("Corner maxima", maxima, "largest excess", max(gaps))
    assert max(gaps) == (-47, -11, -12)[k-6]


if __name__ == "__main__":
    for degree in (6, 7, 8):
        compare(degree)

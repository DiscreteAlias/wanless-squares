"""Third verification of the five-eighths and mixed-pair comparisons.

Generate orbits by adjacent column swaps and transpose. Count the labeled
observations for the signed tests. Recover coefficients by finite differences
after changing coordinates to s=t/(1+t), sampling at t=0,...,9.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from json import loads
from math import comb, factorial, lcm
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required")

ROOT = Path(__file__).resolve().parents[2] / "intervals"
SCALE = 10**10
# Deficiency corners in ten-thousandths, cap corners in eighths, segment
# count and floor of 10^12 times the minimum. Outside uses a moving corner.
CASES = {
    "whole":   ((0,), (1,), 36, 5456832141),
    "outside": ((0, 1), (0,), 8, 2919832694),
    "top":     ((0, 4500), (1,), 25, 3929878114),
    "broad":   ((800, 4500), (0, 1), 8, 769549140),
    "middle":  ((400, 800), (0,), 2, 4335235529),
    "tail":    ((130, 400), (0,), 4, 2937323312),
    "fixed":   ((50, 130), (0,), 46, 254278208),
    "move":    ((45, 130), (0,), 42, 137326755),
}
CHILD = ("whole", "outside")


def actions(m):
    for k in (0, 4, 8):
        yield (m & ~(255 << k)) | ((m & (15 << k)) << 4) | ((m & (240 << k)) >> 4)
    yield sum(((m >> (i+4*j)) & 1) << (4*i+j) for i, j in product(range(4), repeat=2))


def bit(i, j):
    return 1 << (4*j+i)


def observations():
    ids = [-1]*65536
    serial = 0
    for m in range(65536):
        if ids[m] >= 0:
            continue
        stack = [m]
        ids[m] = serial
        while stack:
            for n in actions(stack.pop()):
                if ids[n] == -1:
                    ids[n] = serial
                    stack.append(n)
                assert ids[n] == serial
        serial += 1
    assert serial == 192
    raw = loads((ROOT/"half-cut/tests.json").read_text())
    assert [len(raw[k]) for k in ("deg", "cap", "edge", "rect")] == [426, 102, 26, 6]
    events = defaultdict(lambda: defaultdict(list))

    def register(h, w, p, group, index, a, b=0):
        mask = sum(bit(i, j) for i in range(h) for j in range(w))
        assert mask & p == p and not (mask & (a | b)) and a & b == 0
        events[mask][p].append((group, index, a, b))

    for k, (h, w, p, a, b) in enumerate(raw["deg"]):
        assert a in [bit(i, w) for i in range(h)]
        assert b in {(4, 3): [0], (4, 2): [bit(i, 3) for i in range(4)],
                     (3, 3): [bit(3, j) for j in range(3)]}[h, w]
        register(h, w, p, 0, k, a, b)
    for k, (p, i, j) in enumerate(raw["cap"]):
        assert 0 <= i < 3 and 0 <= j < 3
        register(3, 3, p, 1, k, bit(i, 3) | bit(3, j) | bit(3, 3))
    for k, p in enumerate(raw["edge"]):
        register(3, 3, p, 2, k, bit(3, 3))
    for k, p in enumerate(raw["rect"]):
        register(2, 2, p, 3, k, sum(bit(i, j) for i, j in product((2, 3), repeat=2)))

    # Coefficients of N^2, N^3, N^4, zN^2, eN^2, B in minus N^4 times each test.
    basis = defaultdict(Counter)
    totals = [[0]*4 for _ in range(serial)]
    for m, r in enumerate(ids):
        v = totals[r]
        v[0] += 1
        v[1] += (m & 51 == 51)
        v[2] += m & 1
        v[3] += (m & 17 == 17)
        for mask, patterns in events.items():
            for group, k, a, b in patterns.get(m & mask, ()):
                yes = int(m & a == a)
                out = basis[group, k]
                if group == 0:
                    if b:
                        two = int(m & b == b)
                        out[r, 0] -= 1
                        out[r, 1] += yes+two
                        out[r, 2] -= yes*two
                    else:
                        out[r, 1] -= 1
                        out[r, 2] += yes
                elif group == 1:
                    out[r, 0] -= 1
                    out[r, 2] += yes
                    out[r, 3] += 1
                elif group == 2:
                    out[r, 1] -= 1
                    out[r, 2] += yes
                    out[r, 4] += 1
                else:
                    out[r, 5] += 1
                    out[r, 2] -= yes
    assert len(basis) == 560 and list(map(sum, zip(*totals))) == [65536, 4096, 32768, 16384]
    return totals, basis


def inverse():
    # Entry k,j gives the contribution of sample j to 9! times [t^k].
    inv = [[0]*10 for _ in range(10)]
    poly = [1]
    for h in range(10):
        for k, s in enumerate(poly):
            for j in range(h+1):
                inv[k][j] += s*comb(h, j)*(-1)**(h-j)*factorial(9)//factorial(h)
        poly = [a-h*b for a, b in zip([0]+poly, poly+[0])]
    for k in range(10):
        for d in range(10):
            assert sum(a*j**d for j, a in enumerate(inv[k])) == factorial(9)*(d == k)
    return inv


def sample(key, E, x, i, j):
    # E is the common denominator. All returned factors are scaled by E^8.
    e, z = E*i//10000, E*j//8
    if key == "mixed":
        assert x % 5 == E % 2500 == 0
        e, z = i*E//100, j*E//100
        n = 2*E-x
        h = min(E//50, x//5)
        a = x+h
        bonus = 3*max(0, 400*x-121*E)
        assert bonus % 8000 == 0
        B = (E+h-bonus//8000)*E**3 + (E-a)**4 + a**4 + 3*h*(E-h)**2*E - 66*e*z*E**2//25
        return B*n**4, n**8, [n**2*E**6, n**3*E**5, n**4*E**4,
                               z*n**2*E**5, e*n**2*E**5, B*E**4]
    if key in CHILD:
        side = 3 if key == "whole" else 2
        if key == "outside":
            e = z = E//8 if i else x//10
            assert i or 10*e == x
        n = side*E-x
        lengths = [E-x, x, E-2*x, 3*x-E]
        base = side-1
    else:
        base = 2 if key == "top" else 1
        n = base*E+x
        lengths = [x, E-x, 2*x-E, 2*E-3*x, 5*x-3*E]
    assert min(lengths) >= 0 and E % 80000 == 0
    fee = z if key in ("top", "broad") else e
    B = base*E**4+sum(y**4 for y in lengths)-7*e*fee*E**2//4
    factors = [n**2*E**6, n**3*E**5, n**4*E**4, z*n**2*E**5, e*n**2*E**5, B*E**4]
    if key == "move":
        factors += [(n-9*e//8+9*E//4000)*n**4*E**3, -2*n**6*E**2, n**7*E]
    return B*n**4, n**8, factors


def verify(key, totals, basis, inv, folder=ROOT/"five-eighths"):
    if key == "mixed":
        es, zs, segments, minimum = (0, 41), (0, 16), 42, 3770171047
    else:
        es, zs, segments, minimum = CASES[key]
    kernel = 426*len(es)*len(zs)
    edge = kernel+102*(1 if key in CHILD else len(es))
    rect = edge+26*len(zs)
    end = rect+6+(key == "move")
    nodes = []
    weights = negative = 0
    for file in sorted(folder.glob(key+"-*.json")):
        for s, rel in loads(file.read_text()):
            assert type(s) is str and len(dict(rel)) == len(rel)
            for k, g in rel:
                assert type(k) is type(g) is int and 0 <= k < end
                assert g > 0 or (g < 0 and edge <= k < rect)
                weights += 1
                negative += g < 0
            nodes.append((Q(s), dict(rel)))
    lo, hi = (Q(1, 3), Q(2, 5)) if key in CHILD else (Q(3, 5), Q(5, 8))
    if key == "mixed":
        lo, hi = Q(1, 22), Q(3, 8)
        assert {Q(1, 10), Q(121, 400)} <= {p for p, _ in nodes}
    assert len(nodes) == segments+1 and nodes[0][0] == lo and nodes[-1][0] == hi
    count, best = 0, 10**50
    for a, b in product(range(len(es)), range(len(zs))):
        offsets = [426*(a+len(es)*b), kernel+(0 if key in CHILD else 102*a),
                   edge+26*b, rect]
        arr = []
        for x, prices in nodes:
            cols = [[0]*6 for _ in totals]
            for (f, k), entries in basis.items():
                w = prices.get(offsets[f]+k, 0)
                if w:
                    for (r, c), n in entries.items():
                        cols[r][c] += n*w
            if key == "move":
                for col, (size, _, one, both) in zip(cols, totals):
                    col.extend(n*prices.get(rect+6, 0) for n in (size, one, both))
            arr.append((x, cols))
        for (left, ca), (right, cb) in zip(arr, arr[1:]):
            assert right > left
            D = 80000*lcm(left.denominator, right.denominator)
            samples = [[] for _ in totals]
            for t in range(10):
                E = D*(1+t)
                x = int(left*D)+t*int(right*D)
                high, low, factors = sample(key, E, x, es[a], zs[b])
                for r, (size, tr, _, _) in enumerate(totals):
                    obs = (size*high-tr*low)*(1+t)*SCALE
                    obs += sum((p+t*q)*f for p, q, f in zip(ca[r], cb[r], factors, strict=True))
                    samples[r].append(obs)
            for r, values in enumerate(samples):
                for k, row in enumerate(inv):
                    c = sum(u*v for u, v in zip(row, values))
                    assert c > 0
                    best = min(best, c*10**12//(totals[r][0]*D**8*SCALE*factorial(9)*comb(9, k)))
                    count += 1
    assert best == minimum and count == segments*len(es)*len(zs)*1920
    print(key, segments, count, best, weights, negative, flush=True)
    return segments, count, weights, negative


if __name__ == "__main__":
    args = (*observations(), inverse())
    if sys.argv[1:] == ["mixed"]:
        assert verify("mixed", *args) == (42, 322560, 11644, 381)
        sys.exit(0)
    if sys.argv[1:]:
        raise ValueError("Use the single option mixed or no options")
    result = tuple(map(sum, zip(*(verify(key, *args) for key in CASES))))
    print("Segments, positive coefficients, prices, negative edge prices", result)
    assert result == (171, 618240, 42178, 1708)

"""Integer witness at a=3/8 with one extra conditional square.

The witness has the 2701 fixed, 13 rectangle and 88 fresh
multipliers of law.py followed by one extra nonnegative multiplier.
No kernel multiplier is used.
"""
from fractions import Fraction as Q
from json import loads
from math import lcm
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'five-sevenths'))
import law


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check(data, weights, divisor):
    require(type(divisor) is int and divisor > 0, 'divisor')
    require(type(weights) is list and len(weights) == 2803 and
            all(type(v) is int for v in weights), 'integer vector')
    fixed, rect, edge = weights[:2701], weights[2701:2714], weights[2714:-1]
    extra = weights[-1]
    require(min(fixed[:2576] + rect) >= 0 and extra > 0, 'multiplier sign')

    N, e = Q(11, 8), Q(117, 20000)
    p = 1/N
    B = Q(1069, 1024) - 2*e**2 - Q(8, 3)*e**3
    require(B == Q('1.043876333629'), 'target')
    correction = Q(1, 10**9)*(divisor + max(rect)*p**4)
    # Orbit sums of the old events and score, with their signed weights.
    m, s, d0, d1, d2, _, _, eh, eo, rh, ro = law.assemble(
        data, fixed, [0]*536, edge, rect)

    # Conditional on the orientation and four row draws let q_j be the
    # probability of exact column word j. The expression below has mean
    # E[q_7 q_11 q_15 (q_13 - q_6)^2]. Each exact event contributes once.
    ids = {t:i for i,t in enumerate(law.patterns(5))}
    def index(u, v):
        return ids[law.canon((7,11,15,u,v))]
    i, j, k = index(13,13), index(6,6), index(13,6)
    require((i,j,k) == (1045,929,1022), 'extra event orbits')
    col = [0]*len(m)
    col[i] += 1
    col[j] += 1
    col[k] -= 2

    # Check the unnormalized orbit slack D*(B-F-R) less a uniform
    # correction for the fresh-rectangle means. Clear all denominators.
    mult = [B*divisor-correction, -N**4*divisor, -1, -p, -p*p,
            1, -(p-e*p*p), -1, B*p**4, -extra]
    den = lcm(*(v.denominator for v in mult))
    coef = [int(v*den) for v in mult]
    terms = (m,s,d0,d1,d2,eh,eo,rh,ro,col)
    values = [sum(a*b for a,b in zip(coef, row, strict=True))
              for row in zip(*terms, strict=True)]
    require(len(values) == 1053 and min(values) > 0, 'corrected orbit bound')
    minimum = min(Q(v, den*divisor*mass) for v, mass in zip(values,m,strict=True))
    return B, minimum


if __name__ == '__main__':
    doc = loads(Path(__file__).with_name('point.json').read_text())
    B, minimum = check(law.build(), doc['weights'], doc['divisor'])
    print('PASS point 11/8 117/20000 target', B, 'gap 1/1000000000')
    print('PASS one conditional square, 1053 orbits, corrected minimum floor times 10^12',
          int(minimum*10**12))

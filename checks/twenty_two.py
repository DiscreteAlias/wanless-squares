"""Exact arithmetic for docs/twenty-two.md.

The bootstrap uses concave quadratics checked at both endpoints.
The final finite controls test the grid minimizer independently.
"""
from fractions import Fraction as Q
from itertools import product


def check(test, name):
    if not test:
        raise ArithmeticError(name)


U = Q(1, 22)
D = 1-U-(1-U)**4


def partition():
    z = Q('.067')
    check(9*z*z+(9*z+Q(14, 3))*z < Q('.4'), 'positive coefficient')
    check(-Q(4, 3)+Q('8.30')*z+1-Q('6.25')*z < 0, 'flow coefficient')
    check(2-Q('8.95')*z >= Q('1.4'), 'prefix')
    check(D/Q('.70') < Q('.18') and U+D/Q('.60') < Q('.5'), 'prefix size')
    check(z*(2-U) > D and Q('.82')-U > Q('.50'), 'next score and rounding')
    t = Q('.18')
    check(Q('.10')*Q('.90') == t/2, 'hole threshold')
    check(2-Q('.10')-t/2 >= Q('1.81'), 'imbalance')
    check(4*Q('.81')*Q('.31') >= 1 and Q('4.31')*Q('.90') >= 2,
          'imbalance square and negative offset')
    check(t/Q('.90')**2 <= Q('.224'), 'positive cubes')
    check(Q('5.155')+Q('.806')**2/Q('.90') <= Q('5.88'), 'coarse constant')
    a = Q('2.71')
    check(2*a-4-(Q('5.88')*a*a-Q('2.61')*a+Q('.90')-6)*U-4*U**2 > 0,
          'small endpoint')
    check(2*t-Q('5.88')*t*t-(4-Q('2.61')*t)*U-Q('.90')*U**2 > 0,
          'large endpoint')
    print('Selection, rounding and coarse crossing constants passed')


def bootstrap():
    t = Q('2.71')*U
    a = t/(1-t)
    b = a-U
    h = t-U+a*a/2+b*b
    check(t <= Q('.125') and a <= Q('.143') and b <= Q('.10'), 'box')
    check(h <= Q('2.13')*U and h < Q('.10') and a*a/2+b*b <= U,
          'initial holes')
    t, b, h = Q('.125'), Q('.10'), Q('.10')
    check(4+2*b+(6+6*b)/2 <= Q('7.5') and 1+4*b <= Q('1.4'), 'nonnegative')
    check(3/(1-t) < 4 and 7+10*b <= 8 and (6+2*b)/4 <= Q('1.56'), 'mixed')
    check((9+8*b-8) <= Q('4.2') and 8+12*b <= Q('9.2'), 'two negative 0, 1')
    check(3*t+Q('5.4')*h+4*h*h < 2, 'two negative 2')
    bounds = [('2.71', '2.13'), ('2.45', '1.27'), ('2', '.88'), ('1.50', '.45'),
              ('1.22', '.20'), ('1.10', '.093'), ('1.07', '.065'), ('1.05', '.045'),
              ('1.035', '.033'), ('1.026', '.024'), ('1.02', '.019')]
    for old, new in zip(bounds[:-1], bounds[1:], strict=True):
        t, h = map(Q, old)
        tn, hn = map(Q, new)
        a = t/(1-t*U)
        b = a-1
        rhs = U*(6*t+6*a**4*U**2-6+4*U
                 + min(t*t+4*a*b*t*U, a*a*t*U+10*a*h+5*h*h))
        for y in (hn, h):
            loss = 2-U*(2*b+max(Q('7.5')*t+Q('1.4')*y+Q('.1')*a*a*U,
                                Q('4.2')*t+8*y+Q('1.56')*t*t*U,
                                3*t+Q('9.2')*y))
            check(y*loss > rhs, ('hole endpoint', old, y))
        check(1+hn/(1-t*U) < tn, ('crossing improvement', old))
    print('Local hole charges and', len(bounds)-1, 'bootstrap steps passed')


def comparison():
    t, a, b, h = Q('1.02')*U, Q('1.08')*U, Q('.08')*U, Q('.02')*U
    check(t/(1-t) <= a and b == a-U and b <= Q('.01'), 'final box')
    check(2-2*b-(10+2*b)*a-8*a*b-(9+8*b)*h >= Q('1.48'), 'final charge')
    check(1/(1-a) < Q('1.1') and (1+4*a)/(1-a) < Q('1.30'), 'main groups')
    check(Q('1.1')*a*a < Q('.06')*U, 'quadratic tail')
    check(2*U/(1-t)+6*h+Q('1.30')*a < Q('3.65')*U, 'quadratic holes')
    check(Q('1.1')*a < Q('.055') and 6*(Q('1.04')**2+a) < 7, 'edit cost')
    for delta, holes in ((1, 0), (0, 1)):
        w = Q('1.01')*delta+2*holes
        e = Q('.055')*delta+2*holes
        k = Q('2.11')*delta+4*holes
        check(2*(delta+e) <= k, 'total movement')
        x = Q('4.2')*delta+Q('9.1')*holes
        check(2*w+Q('1.01')*k+holes <= x, 'crossing mass movement')
        p = Q('40.1')*delta+81*holes
        check(11*k+4*x <= p, 'cubic cost')
        g = a*k/2+2*holes
        f = Q('1.01')*e+2*holes
        r = Q('1.35')*delta+15*holes
        check(w+2*g+2*f+a*k <= r, 'repair')
        check(p+4*r+2*w+4*(w+holes) <= 52*delta+157*holes, 'walk coefficients')
    check(52*a*a < Q('2.82')*U, 'strict tail comparison')
    check(Q('10.95')*U+157*a*a+8*a+6*h < Q('1.48'), 'strict hole comparison')
    print('Repair and strict comparison constants passed')


def median_controls():
    # These finite tests supplement the proof of the grid minimization.
    count = 0
    for u in range(1, 6):
        for p, q, r, s in product(range(u+3), repeat=4):
            c, d = u-r, u-s
            exact = min(max(0, p-t)+max(0, q-t)+max(0, t-c)+max(0, t-d)
                        for t in range(u+1))
            check(exact == max(0, p-c, p-d, q-c, q-d, p+q-c-d), (u, p, q, c, d))
            count += 1
    print('Grid median controls:', count)


if __name__ == '__main__':
    partition()
    bootstrap()
    comparison()
    median_controls()

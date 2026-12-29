"""Exact scalar checks for docs/twenty-eight.md.

The polynomial checks use shifted power coefficients. The bootstrap
substitutes interval upper bounds, with no grid sampling of u.
"""
from fractions import Fraction as Q
from itertools import product


def check(test, name):
    if not test:
        raise ArithmeticError(name)


U = Q(1, 28)
D = 1-U-(1-U)**4


def shifted(poly, shift, degree):
    """Interpolate a polynomial of known degree in its shifted variable."""
    coefficients = [Q(0)]*(degree+1)
    basis = [Q(1)]
    for k in range(degree+1):
        rem = poly(shift+k)-sum(c*k**i for i, c in enumerate(coefficients))
        multiplier = rem/sum(c*k**i for i, c in enumerate(basis))
        for i, c in enumerate(basis):
            coefficients[i] += multiplier*c
        basis = [a-k*b for a, b in zip([0]+basis, basis+[0], strict=True)]
    return coefficients


def partition():
    check(9*D < 1 and 9*D/(2-9*D) < Q('.814'), 'bad mass')
    check(U+Q('.814')+3*D/2 < 1, 'group count')

    def gaps(b):
        x = D-2*b/(9*(1+b))
        r = Q(5, 6)-b
        t = 3*x/(2*(1-b)**2)+b/(9*(1+b))
        factor = (1+b)*(1-b)**2
        return factor*(Q('.195')-t), factor*r*(1-b-3*x/(2*r)-t)

    a, b, c, d = shifted(lambda x: gaps(x)[0], Q('.6'), 3)
    check(a > Q('.000044') and 0 < b < Q('.001'), 'first gap linear')
    check(d > 0 and c-Q('.6')*d > Q('.127'), 'first gap quadratic')
    check(Q('.001')**2 < 4*Q('.000044')*Q('.127'), 'first gap positive')
    a, b, c, d, e, f = shifted(lambda x: gaps(x)[1], Q('.75'), 5)
    check(a > Q('.000147') and -Q('.001024') <= b <= 0, 'second gap linear')
    check(c > Q('.081') and -Q('1.007') <= d <= 0, 'second gap quadratic')
    check(e > 1 and f == 1 and e-Q('.75')*f > 0, 'second gap quartic')
    check(a+Q('.064')*b > 0 and c+Q('.064')*d > 0, 'second gap positive')

    t = Q('.195')
    check(Q('.11')*Q('.89') > t/2 and 1-t-U > Q('.5'), 'moves')
    check(2-Q('.11')-t/2 >= Q('1.79'), 'imbalance')
    check(4*Q('1.79')*Q('.14') >= 1, 'imbalance square')
    check(t/Q('.89')**2 <= Q('.25'), 'positive cubes')
    check(Q('5.57')+Q('.84')**2/Q('.89') <= Q('6.37'), 'coarse constant')
    a = Q('2.55')
    check(2*a-4-(Q('6.37')*a*a-Q('2.57')*a+Q('.89')-6)*U-4*U**2 > 0,
          'small endpoint')
    check(2*t-Q('6.37')*t*t-Q('.89')*U**2-1+(1-U)**4 > 0, 'large endpoint')
    print('Partition polynomials and coarse crossing bound passed')


def bootstrap():
    t = Q('2.55')*U
    a = t/(1-t)
    b = a-U
    h = t-U+a*a/2+b*b
    check(t <= Q('.0911') and a <= Q('.101') and b <= Q('.065'), 'box')
    check(h <= Q('1.81')*U, 'initial holes')
    t, b, h = Q('.0911'), Q('.065'), Q('1.81')*U
    check(4+2*b+b*t/(1-t)**2 < Q('4.15'), 'nonnegative sum, flow')
    check(1+4*b+(6+6*b)/(1-t) < Q('9.53'), 'nonnegative sum, holes')
    check(4*b+8*t < 1 and 3/(1-t) < 4 and 9+8*b <= Q('9.53'), 'mixed')
    check((2+4*b)*h+3*t < 2 and 11+12*b <= Q('11.79'), 'two negative')
    bounds = [('2.55', '1.81'), ('2.48', '1.34'), ('2.11', '1.01'),
              ('1.67', '.62'), ('1.34', '.32'), ('1.18', '.17'),
              ('1.08', '.08'), ('1.04', '.04'), ('1.02', '.02')]
    for old, new in zip(bounds[:-1], bounds[1:], strict=True):
        t, h = map(Q, old)
        tn, hn = map(Q, new)
        a = t/(1-t*U)
        b = a-1
        loss = 2-U*(2*b+max(Q('4.15')*t+Q('9.53')*h, 3*t+Q('11.79')*h))
        rhs = (6*t+6*a**4*U**2-6+4*U
               + min(3*t*t+4*a*b*t*U, a*a*t*U+10*a*h+5*h*h))
        check(loss > 0 and 0 < rhs*U/loss < hn, ('hole improvement', old))
        check(1+rhs*U/loss/(1-t*U) < tn, ('crossing improvement', old))
    print('Local hole charges and', len(bounds)-1, 'bootstrap steps passed')


def comparison():
    t, a, b, h = Q('1.02')*U, Q('1.07')*U, Q('.07')*U, Q('.02')*U
    check(t/(1-t) <= a and b == a-U and b <= Q('.01'), 'final box')
    check(2-2*b-(10+2*b)*a-8*a*b-(9+8*b)*h >= Q('1.59'), 'final charge')
    check(1/(1-a) < Q('1.1') and (1+4*a)/(1-a) < Q('1.25'), 'main groups')
    check(Q('1.1')*a*a < Q('.05')*U, 'quadratic tail')
    check(4*U+6*h+Q('1.25')*a < Q('5.5')*U, 'quadratic holes')
    check(Q('1.1')*a < Q('.043') and 6*(Q('1.04')**2+a) < 7, 'edit cost')
    for delta, holes in ((1, 0), (0, 1)):
        w = Q('1.01')*delta+2*holes
        e = Q('.043')*delta+2*holes
        k = Q('2.09')*delta+4*holes
        check(2*(delta+e) <= k, 'total movement')
        x = Q('4.2')*delta+Q('9.1')*holes
        check(2*w+Q('1.01')*k+holes <= x, 'crossing mass movement')
        p = 40*delta+81*holes
        check(11*k+4*x <= p, 'cubic cost')
        g = a*k/2+2*holes
        f = Q('1.01')*e+2*holes
        r = Q('1.3')*delta+15*holes
        check(w+2*g+2*f+a*k <= r, 'repair')
        check(p+4*(w+r)+8*(w+holes) <= 58*delta+173*holes, 'walk coefficients')
    check(58*a*a < Q('2.85')*U, 'strict tail comparison')
    check(Q('16.5')*U+173*a*a+16*a+8*h < Q('1.59'), 'strict hole comparison')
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

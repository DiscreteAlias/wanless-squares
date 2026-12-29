"""Independent exact checks for the upper interval. No project imports or data reads."""
from fractions import Fraction as F


def require(condition):
    if not condition:
        raise ArithmeticError("failed exact comparison")


def show(label, value):
    print(f"{label:44s} {str(value):>28s}  {float(value):.12f}")


def post_direct_example():
    # Row i is joined to i..i+69 in the original circulant.
    rows = [{(i + j) % 170 for j in range(70)} for i in range(170)]
    original = [s.copy() for s in rows]

    def excessive():
        return ({i for i, s in enumerate(rows) if len(s) > 70},
                {j for j in range(170) if sum(j in s for s in rows) > 70})

    for i, j in [(0, 100), (20, 0)]:
        require(j not in rows[i])
        rows[i].add(j)
    require(excessive() == ({0, 20}, {0, 100}))
    rows[0].remove(0)
    require(excessive() == ({20}, {100}))
    require(100 not in rows[20])
    require(0 in rows[20] and 100 in rows[0] and 0 not in rows[0])
    rows[20].remove(0)
    rows[0].remove(100)
    rows[0].add(0)
    require(rows == original)
    print("Verified the distinction between pre-direct and post-direct excessive sets.")


def test():
    low, high, eta, saving = F(349, 500), F(5, 7), F(1, 1000), F(17, 100)
    max_a, max_h, max_p, tau = high, F('.0041'), F('.0017'), F('.20')
    require(not any(F('.7') <= F(i, k) <= high
                    for k in range(1, 7) for i in range(k + 1)))
    require(max_h * (1 - max_h) > 2*eta)
    require(max_p * (1 - max_h + tau) > 2*eta)
    require(F('.7') - max_p > low and max_h + F(1, 7) < F(1, 4))

    ymin, ymax = F(2, 5), F('.433')
    require(ymin == 1/high - 1 and 1/low - 1 < ymax)
    require(0 < 1/ymax - 2 <= 1/ymin - 2 <= F(1, 2))
    caphole = F(31, 1000)
    delta_upper = saving*eta/low**4
    require(4*delta_upper < F('.0029'))
    show("Deep margin after rescaling", F('.0029') - 4*delta_upper)

    # Filling on the larger grid. The fractional two-trim loss leaves
    # a fraction 1-E/(1-v). We simultaneously worsen every input.
    E = caphole*high**2
    unmet = E/(1-high)
    require(low*(1-high) - E > max_p + unmet)
    growth = ((low*(2*low - 1) - E)*(1-unmet)
              - 2*high*E - 2*high**2*unmet - (2*high + max_p)*E)
    require(growth > F('.14446'))
    show("Growth per p", growth)

    # Minimum integer degrees from edge counts. A second unit of
    # excess is mandatory when there is a final crossing.
    d1, d2 = 32, 45
    require((d1-1)**2*eta < 1 <= d1**2*eta)
    require((d2-1)**2*eta < 2 <= d2**2*eta)
    hc, pc, rc = F('.067'), F('.060'), F('.34')
    require(hc*(1-hc) > 2*caphole)
    require(pc*(1 + F('.11') - pc) > 2*caphole)
    require(hc + 1/(low*d1) < F('.25') and ymin-pc >= rc)

    m, w = F('.89'), F('.83')
    require(w == 1-rc/2)
    require(1 - rc*(1-rc)/2 < m)
    require(ymax < m/2 and m - rc*(m-rc)/2 <= w)
    require(F('1.11')*w < F('.94'))
    require(F('1.11')*(1-ymin/2) < m and F('.555') < 2*rc)
    require(m + 2*pc*ymax < 2*w)
    base = 2 - ymax - ymax**2
    for gamma, cost, coeff in [(F('.94'), 13, F('.439')), (m, 19, F('.489'))]:
        # The maximum of a reciprocal sum with a fixed lower bound
        # for each term and for their sum occurs at the extreme split.
        cplus = 4 + gamma/(gamma-w)
        czero = 4 + gamma/(gamma-F('.80')) + 1/gamma
        require(max(cplus, czero) < cost)
        require(base - gamma > coeff)
        show(f"Child quadratic bound at gamma >= {gamma}", max(cplus, czero))
    t0 = F('.0018')
    concave = lambda t: (F('.439') - 13*t)*t
    slack = min(concave(t0), concave(caphole)) - delta_upper
    require(slack > 0)
    show("First child pass minimum slack", slack)
    rate = F('.454')
    require(F('.489') - 19*t0 > rate)
    require(rate*low**2 > saving)
    require(F(3, 4)*low**2 > saving)
    require(low*(low - eta/F('.010')) > F('.40'))

    L, fee = F('.023'), F('.033')
    require(max(F('.020'), F(1, d2)) <= L)
    # Leaving the unmarked product factor as w/m gives an
    # independent, slightly sharper coefficient than replacing it by one.
    intercept = 2*m - base + (4 + 2*w/m)*t0 + 2*(1+w)*L/low
    require(intercept < F('.535'))
    show("Marked affine intercept upper bound", intercept)
    cross = (rate + F('.535'))/m
    require(0 < cross < 2)
    def marked_slack(z):
        return low**2*max(rate, m*z-F('.535')) - saving*z - fee*(2-z)
    # Piecewise affine, so enumeration at its two ends and one break is exact.
    credit = min(marked_slack(x) for x in (0, cross, 2))
    require(credit > 0)
    show("Marked credit minimum slack", credit)
    require(2*high**2*t0 + 2*eta < F('.004'))
    for bound, d, charge, floor in [(L, d2, fee, F('.23')),
                                     (F('.032'), d1, F('.046'), F('.22'))]:
        require(bound >= max(F('.020'), F(1,d)))
        require(2*high*bound < charge)
        require(low*(2*low - 1) - 2*high*bound - F('.004') > floor)
        require(min(floor, F('.4') - charge) > saving)

    W, L0, K0 = F('.651'), F('-.055'), F('4.45')
    require(1-low/2 <= W and 1-high-high**2+saving >= L0)
    require((1-high+high**2)/2 < F('.4'))
    caps = max(F('.8'), F('.4') + W, (1 + tau)*W)
    require(4*(caps-L0+(F('3.5')+W/F('.4'))*eta) < K0)
    kappa = F('.14')
    require(1 - 4*kappa <= K0*tau)
    S = K0*eta + F(1, 10**9)
    require(max(S,max_p) < F('.033') and F('5.5')*S < 1)
    z, q = F('1.04'), F('2.17')
    require(1/(1-2*S) <= z and 2*z*z < q)
    # Derive Bands (4) on the smaller range directly. The terms
    # (2+.54)t^2 and 4*1.04*(S-t)*t have a nonpositive joint t^2 coefficient.
    require(1/(2-(1+z)*S) < F('.54'))
    require(2+F('.54') < 4*z)
    require(3*z*max_p+3*z**2*S+z**3*S < F('.23'))
    require(4*z+F('.23') < 4*F('1.10'))

    rho, gamma, xi, M = F('.89'), F('.910'), F('.011'), F('.78')
    active, excess = 2*rho-1, F('.0069')
    require(active > high and (rho-excess)**2 < active)
    require(excess < high*(active-high)/2)
    require(W >= 1-high/2)
    require(high+W*(1-high)+excess < gamma)
    require(1-high*(1-high)/2+xi < gamma)
    require(max(W*(1+tau), W+xi, 2*xi) < gamma)
    require(1-tau < gamma)
    # Uniform bound on the shift suffices also for the individual cap.
    require(1-tau-high*(1-tau-high)/2+excess < M)
    require(W <= M and M < gamma < 2*M)
    basecost = F('1.10') + F('.5') + F('3.5')
    jplus = basecost + W*gamma/((gamma-M)*M) + 1/rho
    k = gamma-W
    require(gamma-2*xi <= rho and k < rho and k+rho >= gamma)
    rs, rp = gamma/(k*W), 1/(k*W)
    require(rs <= F('5.4') and rp <= 6)
    jzero = basecost + W*rs + q*rho + 2*z + rho*rp
    require(jplus < 13 and jzero < 18)
    show("Outer quadratic bound for p>0", jplus)
    show("Outer quadratic bound for p=0", jzero)
    pcoef = kappa - max_p**2/4 - F('1.10')*S
    ecoef = 1+L0-gamma - 18*eta
    icoef = 1-rho - 18*(S+eta)
    require(pcoef > F('.135') and ecoef >= F('.017') and icoef > F('.011'))
    show("Outer p coefficient", pcoef)
    show("Outer e coefficient", ecoef)
    show("Outer I coefficient", icoef)


if __name__ == '__main__':
    post_direct_example()
    test()
    print("All exact scalar checks passed. These do not check the numerical hypotheses.")

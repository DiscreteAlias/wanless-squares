"""Exact scalar checks for the five-sevenths trace-to-Hamming argument.

Run with Python 3. Uses no search, external data, or floating point.
The structural hypotheses require a separate mathematical argument.
"""
from fractions import Fraction as F

checks = 0


def require(truth, label):
    global checks
    checks += 1
    if not truth:
        raise ValueError(label)


a, eta, tau = F("0.5"), F(".002"), F(".29")
h, p, v = F(".0041"), F(".0032"), F(".496")
W, L, kappa = F(".754"), F(".25"), F(".17")
K, S = F("3.66"), F(".00733")
gamma, xi, rho, J = F("1.18"), F(".18"), F(".825"), 17
base = F("1.10") + F(".5") + F("2.5")
D = F("4e-10")

# Moving the cut and comparing the two optima.
require(h * (1 - h) > 2 * eta and h + F(1, 5) < F(".25"), "local moves")
require((1 - h + tau) * p > 2 * eta and a - p > v, "p,v")
require(a**2 + a * v + v**2 > 4 * kappa, "cubic upper bound")
require(1 - a - a**2 == L and 1 - v / 2 < W, "L and W")
require(v * (1 - v) >= F(".2"), "A0 envelope")
cap = F(".4")
P0 = max(2 * cap, cap + W, (1 + tau) * W)
require(P0 == F("1.154"), "cap sum")
k0 = 4 * (P0 - L + (F("2.5") + W / cap) * eta)
require(k0 < K and 1 - 4 * kappa <= K * tau, "K1")
require(K * eta + D < S, "preliminary S")
require(max(p, S) < F(".033") and F("5.5") * S < 1 and 2 * F(".13") > S,
        "grouping lemma")

# Paying a shifted internal charge at cap rho.
z = 2 * rho - 1
shift = F(".019")
require(z > a and (rho - shift)**2 < z, "upper bound on shift")
require(shift < v * (z - a) / 2, "shift paid by A1 correction")
require(max(1 + xi, 1) <= gamma, "mixed external charges")
require(max(2 * xi, W + xi, W * (1 + tau)) <= gamma, "u + u'")
require(gamma - 2 * xi <= rho, "c <= rho")
require(1 - tau <= W and 0 < gamma - W <= W, "positive p caps")
r = gamma - W
require(r <= rho, "reciprocal denominator")
require(1 / (1 - 2 * S) < F("1.04") and 2 * F("1.04")**2 < F("2.17"),
        "label offsets")
J_positive = base + W * (1 / r + 1 / W) + 1 / rho
J_zero = base + 2 * W / r + F("2.17") * rho + 2 * F("1.04") + rho / r**2
require(max(J_positive, J_zero) < J, "quadratic cost")
cp = kappa - p**2 / 4 - F("1.10") * S
ce = 1 + L - gamma - J * eta
ci = 1 - rho - J * (S + eta)
require(cp >= F(".16") and ce >= F(".036") and ci >= F(".016"),
        "three half-step coefficients")
require(kappa - p**2 / 4 > F(".15") and ce - F("1.1") * p > F(".03")
        and ci - F("1.1") * p > F(".01"), "printed half-step allocation")
print("Half step passes")
print("  K1 needed at most", k0, "and J costs", J_positive, J_zero)
print("  Coefficients for p, e, I at least", cp, ce, ci)

# At all three nonterminal levels k is at least 2m.
require(F(196, 16 * 175000**2) == D, "square-root threshold")
require(D <= F("1e-9"), "X and Y localization")
require(F(196, 8 * 10000) == F(".00245"), "k Delta")
require(F(".00245") / (4 * F(".002")) == F(".30625") < 1, "k p")
sk = F(".00245") / (4 * F(".01"))
require(sk == F(".06125") < F(".062") and 2 * sk < 1, "k S")
require(D / (4 * F(".01")) == F("1e-8"), "S")
require(2 - F(5, 7) - F(5, 7)**2 == F(38, 49) > F(".7755"), "minimum 1+L")
require(F(".7755") - 4 * F(".062") - F("4.1e-8") > F(".5"),
        "retained trace at each cut")
require(6 <= 2 * 2**2, "Hamming at k >= 2m")
last = F(196, 175000**2)
require(last == F("6.4e-9") < F(".033"), "last grouping")
require(F(196, 10000) == F(".0196") and 2 * F(".0196") < 1, "last k S")
require(1 - 2 * F(".0196") - F("1.6") * last > F(".5"), "last trace")
print("Both m >= 200000 q and m >= max(175000 sqrt(q), 10000 q) pass")

# Optional refinement of the scale threshold.
D2 = F("1e-8")
require(F(196, 16 * 35000**2) == D2, "new half threshold")
require(F(196, 625 * 35000**2) <= F("1e-9"), "new X and Y threshold")
t = F(".108")
require((F(".375") + D2) / F("3.5") < t < F(".11"), "heaviest square")
require(t + F(".0083") < F(".265") and 2 * (1 + t) < F("2.22"),
        "padded comparison domain")
require(F("2.125") - D2 > F("2.1174") and 2 * F(".02") * F("1.02") < F(".09"),
        "fixed then moving cap")
require(K * eta + D2 < S, "half preliminary S, larger shortfall")
s2 = D2 / (4 * F(".01"))
for degree, coeff_p, coeff_e, coeff_i in [
    (7, F(".135"), F(".017"), F(".011")),
    (5, F(".002"), F(".03"), F(".015")),
    (2, F(".15"), F(".03"), F(".01")),
]:
    upper = F(196, degree**3 * 2500) / 4
    p_max = upper / coeff_p
    e_max = upper / coeff_e
    s_max = upper / min(coeff_e, coeff_i)
    require(p_max < 1 and 2 * s_max < 1, "sharper integrality")
    residue = {7: F(5, 7), 5: F(2, 5), 2: F(1, 2)}[degree]
    charge = 2 * s_max + F("4.1") * s2
    require(1 - charge > F(".5"), "sharper I coefficient")
    require(2 - residue - residue**2 - charge - 2 * e_max > F(".5"),
            "sharper e coefficient")
    print("  For k/m =", degree, "bounds on k p, k e, k S are", p_max, e_max, s_max)
last_sk = F(196, 2500)
last_d = F(196, 35000**2)
require(2 * last_sk < 1 and 1 - 2 * last_sk - F("1.6") * last_d > F(".5"),
        "sharper terminal")
require(1 - F(14, 5000) > F(".5") > F(1029, 2500) + F(4802, 2500**2),
        "connected counting margin")
print("Optional m >= max(35000 sqrt(q), 2500 q) also passes")
print(checks, "rational checks passed")

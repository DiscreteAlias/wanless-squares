# Eight elevenths

Run `make eight-elevenths` from the repository root with Python 3.11 or later. This includes the [rational scalar checks](scalars.py) for the graph argument. These are exact comparisons for the parent of the [three-eighths problem](../../docs/three-eighths.md). The [graph argument](../../docs/eight-elevenths.md) proves the comparison for this exact ratio assuming the [three-eighths result](../../docs/three-eighths.md). Run `make three-eighths` for those earlier checks.

Use a square binary matrix with all weighted degrees at most one. Write $N$ for its side mass, $e=N-|A|$, $K=AA^\top A$, and $T=\operatorname{tr}((AA^\top)^2)$, with the vertex mass included in all sums. Set $H=33558/14641$. Each comparison gives $T<B-10^{-9}$ under the listed hypotheses. Endpoints are included. The last column is the floor of the least corrected margin times $10^{12}$, using the scaling below.

| Weights | $N$ | $e$ | Additional requirement | $B$ | Minimum |
|---|---|---|---|---|---:|
| [large](large.json) | $30/11$ | $[.02,.11]$ | $K\le1-Z$, $0\le Z\le.12$ | $H-2.25Ze$ | 323100858 |
| [larger](larger.json) | $30/11$ | $[.11,.26]$ | same | $H-2.25Ze$ | 106350918 |
| [dense](dense.json) | $30/11$ | $[0,.02]$ | $K\le.976$ | $H-.042e$ | 120404495 |
| [bottom](bottom.json) | $19/11$ | $[.0015,.002]$ | none | $H-1-.0041e$ | 837619 |
| [medium](medium.json) | $19/11$ | $[.002,.006]$ | none | $H-1-.0122e$ | 5916618 |
| [upper](upper.json) | $19/11$ | $[.006,.046]$ | none | $H-1-.1e$ | 999051683 |
| [deep](deep.json) | $2+y$ | $0$ | $K\le.963$, $3/8\le y\le.38$ | $2093/1024-.0044+1.5(y-3/8)$ | 580850648 |

The [column checker](certify.py) uses the fixed-side routines of [three eighths](../three-eighths/bounds.py). The [row checker](rowcheck.py) reconstructs the tests and weight layout independently. The first six vectors have the [same layout and interpolation rules](../three-eighths/#uniform-comparisons-at-the-fixed-ratio) as the wide, low and ordinary residual cases there. All weights here are integers divided by $10^9$. No conditional column square is needed in these seven comparisons.

For each orbit the corrected margin is the mean over its labeled arrays of

$$B-F-R-10^{-9}(1+w/N^4),$$

with $F$ the sampled square statistic, $R$ the weighted tests of [Five Sevenths, p. 5](../../docs/Wanless-Five-Sevenths.pdf#page=5), and $w$ the largest rectangle multiplier. The [expectation argument](../three-eighths/#the-previously-obstructed-point) converts positivity to the stated strict inequality. For the outer six comparisons, positivity follows from the 16 corners by separate affinity. This requires 16,848 tests per implementation.

The deep vector has 2,701 degree and transpose weights, 536 cap weights, 13 rectangle weights and 88 edge weights. They stay fixed throughout the interval. At $e=0$, multiplying the margin by $N^4$ gives a polynomial of degree at most eight. The last reported minimum is over the nine degree-eight Bernstein coefficients of each of the 1,053 such polynomials on $[3/8,.38]$. The column checker expands the factors in homogeneous coordinates. The row checker evaluates at nine equally spaced rational points and inverts the evaluation matrix. Both check all 9,477 coefficients. Positive coefficients imply strict positivity everywhere since the basis functions are nonnegative and sum to one.

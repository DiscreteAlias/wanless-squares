# Sampling comparisons from five eighths to two thirds

[Sampling law](../../docs/half-cut.md#4-the-exact-comparisons) · [Test definitions](../half-cut/tests.json) · [Signed removal](../../docs/hole-slope.md#extension-through-one-eighth)

**Claims for review.** Give each vertex mass $1/d$. For a binary square $M$ of side $N$, with all degrees at most one, let $e=N-|M|$ and suppose $MM^\top M\le1-z$ everywhere with integrated products. Let $W$ be the sum of the two integrals of squared shortages. Set
$$
 \ell=x^4+(1-x)^4+(2x-1)^4+2(2-3x)^4,\qquad B=N-x+\ell-\mathrm{cost}.
$$
Each row proves $T(M)<B$ on its closed domain. The first four rows cover $5/8\le x\le 2/3$. All decimals are exact. Only the last five rows require $W/2\le1.115e-\eta/2$.

| Case | $N$ | $e$ | $z$ | Cost | Segments | Positive coefficients | Floor |
|---|---|---|---|---|---:|---:|---:|
| top | $2+x$ | $[0,.45]$ | $1/8$ | $7ze/4$ | 63 | 241,920 | 2,979,151,856 |
| broad | $1+x$ | $[.08,.45]$ | $[0,1/8]$ | $7ze/4$ | 7 | 53,760 | 4,851,601,407 |
| middle | $1+x$ | $[.04,.08]$ | 0 | $7e^2/4$ | 4 | 15,360 | 8,462,923,952 |
| tail | $1+x$ | $[.013,.04]$ | 0 | $7e^2/4$ | 6 | 23,040 | 648,106,028 |

For the next five rows $N=1+x$, $e\in[\eta,.013]$, $z=0$, and the cost is $7e^2/4$.

| Case | $x$ | $\eta$ | Segments | Positive coefficients | Floor |
|---|---|---:|---:|---:|---:|
| mv0 | $[5/8,.635]$ | .00465 | 14 | 53,760 | 139,116,680 |
| mv1 | $[.635,.645]$ | .0044 | 16 | 61,440 | 467,384,391 |
| mv2 | $[.645,.655]$ | .0036 | 20 | 76,800 | 530,174,866 |
| mv3 | $[.655,.66]$ | .00255 | 7 | 26,880 | 37,464,060 |
| mv4 | $[.66,2/3]$ | .0021 | 7 | 26,880 | 663,631,867 |

## Verification

Run `make thirds-comparisons`. [Expansion](expand.py), [interpolation](interpolate.py) and [finite differences](newton.py) check the same **579,840 strictly positive coefficients on 144 segments**. They use the three sets of orbit counts from the earlier checks. The last program reuses the [cut audit](../../checks/cut_audit/newton.py) for the tallies and the Newton transform. Each floor is the integer part of $10^{12}$ times the smallest Bernstein coefficient of the cleared orbit mean. [Negative tests](negative.py) require all three implementations to reject eight mutations, including omission and doubling of the extra moment price.

As in the [preceding interval](../five-eighths/README.md#exact-reproduction), sample with replacement after a fair transposition. Let $F$ be $N^4$ times the all-ones indicator on the first two sampled rows and columns. Under $T\ge B$ take the tests of the sampling law. For the movement rows add
$$
 1.115e-\eta/2-(N-2N^2 U_{00}+N^3 U_{00}U_{01}).
$$
The parenthesis has expectation $W/2$ by conditioning on the first row and orientation. The weighted sum $R$ of tests therefore has nonnegative expectation. The witnesses give strictly positive means of $N^4(B-F-R)$ on all 192 orbits, contradicting $\mathbb E F=T\ge B$.

Read each case's JSON files in filename order, with each row `[knot,[[index,numerator],...]]`, denominator $10^{10}$ and missing prices zero. For each $(e,z)$ corner with $e$ varying fastest use 426 degree prices, then 102 kernel prices per $e$ endpoint, 26 edge prices per $z$ endpoint and six shared rectangle prices in the [original order](../quotient-two/README.md#exact-reproduction). Movement adds the shared price at index 1088. There are 39,307 nonzero prices including 1,324 negative prices, all on signed edge tests of zero expectation.

Replace a quadratic cost by its affine chord on the given deficiency interval. This increases the cost and decreases $B$, so the resulting comparison suffices. Interpolate the weights separately in $e,z$. A price multiplying an $e$-dependent test is independent of $e$, and likewise for $z$. Hence the residual is separately affine. At each corner interpolate prices linearly between knots in $x$. After clearing denominators by $N^4$ the degree is at most nine. Strict positivity of all ten Bernstein coefficients proves the comparison throughout the segment. No tolerance or numerical solver enters verification.

These comparisons control the trace and a moment of the shortages. The [analytic proof](../../docs/connected-thirds.md) uses them to force a zero cut. Run `make connected-thirds` for the comparisons, repair and [scalar checks](cut.py) together.

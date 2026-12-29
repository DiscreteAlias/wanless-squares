# An interval around three eighths

Run `make around-three-eighths` in the repository root to check these certificates and the [scalar inequalities](scalars.py) of the [uniform proof](../../docs/around-three-eighths.md). The target also [constructs the matrices](examples.py) for 135 examples across the exact ratios $2/3$, $3/8$ and $8/11$, and tests degrees, components, trace and square counts. The first examples should have 15, 1,523 and 6,657 squares. This last check tests attainability only.

These comparisons hold for every $a\in[.37495,.37505]$. Use the [same sampling model, labels and signs](../three-eighths/) as at three eighths. Write $T$ for the fourth trace in weighted units of vertex mass, $K=AA^\top A$ and $e=N-|A|$ for the deficit of a binary square of side mass $N$ with all degrees at most one.

Put

$$g_0(a)=2a^4+(1-2a)^4+(3a-1)^4+\min(3a-1,2-5a)^4.$$

Let $P(e)=2e^2+8e^3/3$ and write $L(e)$ for the line joining its values at the two endpoints of the indicated deficit interval. Each row below implies $T<m+g_0(a)-\text{charge}-10^{-9}$ when $N=m+a$. The first two rows require $0\le Z\le.1$. All endpoints are included.

| Vector | $m$ | Deficit | Kernel cap | Charge | Left minimum | Right minimum |
|---|---:|---|---|---|---:|---:|
| first | 2 | $[.03,.085]$ | $1-Z$ | $2.2Ze$ | 815273049 | 786582661 |
| second | 2 | $[.085,.332]$ | $1-Z$ | $2.2Ze$ | 964360507 | 1291921008 |
| low | 2 | $[0,.03]$ | $.97$ | $L(e)$ | 4862333349 | 5273738800 |
| near | 1 | $[.00585,.007]$ | none | $L(e)$ | 35359737 | 42513783 |
| middle | 1 | $[.007,.012]$ | none | $L(e)$ | 121887402 | 124408063 |
| far | 1 | $[.012,.06]$ | none | $L(e)$ | 445231295 | 405747850 |

Run `python3 -I -B intervals/around-three-eighths/bernstein.py` and `python3 -I -B intervals/around-three-eighths/rowproof.py` at the repository root. Each checks 303,264 coefficients. Both report the floors of the minima multiplied by $10^{12}$ as shown. No optimizer is used for verification.

## Interpolation

Use the center vectors from [three eighths](../three-eighths/) with their denominator $10^8$. The left and right JSON vectors here have denominator $10^9$ and use the same ordering. For each half interval, interpolate the actual weights affinely from the center to that endpoint. The near case includes the conditional column square with words $7,11,15,13,6$. Interpolate in $e,Z$ as in the fixed comparison. The cap multipliers are independent of $Z$, the edge multipliers independent of $e$, and the rectangle multipliers independent of both. Thus the corrected inequalities are separately affine in $e,Z$ at fixed $a$. It suffices to check 16 corners on each half.

For each labeled orbit take the mean of

$$N^4\left[B-F-R-10^{-9}(1+w/N^4)\right]$$

where $B=m+g_0(a)-\text{charge}$, $F$ is the sampled square statistic, $R$ the weighted tests and $w$ the maximum rectangle multiplier across the two ends of that half, including the center. The [expectation argument](../three-eighths/#the-previously-obstructed-point) applies pointwise in the parameters. The cleared mean is polynomial of degree at most eight on each half. The two branches of the minimum in $g_0$ meet at the center. The weighted tests have powers of $1/N$ of order at most four, and $B$ is quartic.

[Column enumeration](bernstein.py) expands the polynomial in homogeneous coordinates. [Row enumeration](rowproof.py) inverts the Bernstein evaluation matrix at nine equally spaced points, applying the inverse to the linear functional before summing over each orbit. Both require every degree-eight Bernstein coefficient to be strictly positive. There are $2\cdot16\cdot1053\cdot9$ coefficients. Their positivity suffices on each entire half.

## Why endpoint checks alone failed

Independent feasible weights at the two ends need not interpolate successfully because both the multipliers and the tests depend on $a$. Some trial pairs passed at both endpoints and had negative orbit margins at their midpoint. We searched again allowing corrections to the center vector. For the low and residual cases we also replaced the original linear upper estimates on the removal cost by the chords of $P$. These are valid since $P$ is convex. The first two cases use $2Z(1+Z)\le2.2Z$. The final vectors and exact coefficient checks above suffice without any solver history.

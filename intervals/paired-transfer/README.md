# Continuous comparisons for two linked intervals

Run `make paired-transfer` from the root with Python 3.11 or newer. The standard library suffices. The [uniform transfer proof](../../docs/paired-transfer.md) also uses the fixed-side bound checked in `make three-eighths`. The [rational checks](scalars.py) test the analytic constants and final corner margins. The two checks [by columns](columns.py) and [by rows](rows.py) must each end with

```text
PASS 14 comparisons 41 pieces 1288872 coefficients
```

Each line before this gives a name, exact endpoints, count and minimum floor. The floors are of the cleared, orbit-averaged Bernstein coefficients times $10^{12}$. The smallest is 2258782 on the first `aY` piece. The two methods should agree line by line. To isolate a comparison, pass its name as a positional argument to either program.

## What is proved by the weights

Use the [four by five sampling law](../five-sevenths/law.py), its [derivation on pp. 4–5](../../docs/Wanless-Five-Sevenths.pdf#page=4) and the [additional conditional square](../three-eighths/README.md#two-additional-necessary-conditions). Write $N$ for side mass, $K=AA^\top A$ for the kernel, $T$ for the fourth trace and $e=N-|A|$. Sums include vertex masses. For every binary square with all line degrees at most one, each applicable comparison yields

$$T<B-10^{-9}.$$

Use $Y=[3/8,2/5]$, $X=[5/7,8/11]$ and the following polynomials.

$$
\begin{aligned}
g(a)&=2a^4+(1-2a)^4+(3a-1)^4+(2-5a)^4,\\
b(a)&=a^4(1+g(1/a-1)),\\
h(a)&=a^4+(1-a)^4+(2a-1)^4,\\
P(e)&=2e^2+8e^3/3,\qquad U(e)=2e^2(1+e).
\end{aligned}
$$

The suffix Y means $a\in Y$, $l=g(a)$. The suffix X means $a\in X$, $l=b(a)$. The cap column gives $Z$ in $K\le1-Z$ entrywise. Brackets give a free range for $Z$. In a row with several deficit ranges, take the chord of the named loss over **each** listed range separately.

| Names in order | $N$ | $e$ ranges in order | Cap parameter | $B$ |
|---|---|---|---|---|
| high1Y, high2Y | $2+a$ | $[.03,.085],[.085,.33]$ | $[0,.1]$ | $2+l-2.25Ze$ |
| high1X, high2X | $2+a$ | $[.02,.11],[.11,.26]$ | $[0,.12]$ | $2+l-2.25Ze$ |
| lowY | $2+a$ | $[0,.03]$ | $.03$ | $2+l-.063e$ |
| lowX | $2+a$ | $[0,.02]$ | $.024$ | $2+l-.042e$ |
| aY, bY, cY | $1+a$ | $[.00585,.007],[.007,.012],[.012,.06]$ | none | $1+l-\operatorname{chord} P$ |
| aX, bX, cX | $1+a$ | $[.0015,.002],[.002,.006],[.006,.046]$ | none | $1+l-\operatorname{chord} P$ |
| bridge, $a\in[1/2,2/3]$ | $2+a$ | $[.018,.125]$ | $e$ | $2+h(a)-\operatorname{chord} U$ |
| deep, $a\in[3/8,.406]$ | $2+a$ | $0$ | $.037$ | $2+g(a)-.0012(1+a)^4$ |

Here `bridge` is a new single-deletion inequality. It uses no previously archived Bridge weights. In `deep`, $g$ is just a polynomial even above $2/5$.

## How to read the certificate

Each [gzip file](weights/) is JSON with `name`, rational `lo` and `hi`, denominator `D` ($10^{11}$) and a list `w` of integer control vectors. In the normalized coordinate $t=(a-\mathrm{lo})/(\mathrm{hi}-\mathrm{lo})$, use Bernstein interpolation of degree $k$ equal to the list length minus one. Divide each vector by `D`. At every control use the [same indexing as at three eighths](../three-eighths/README.md#uniform-comparisons-at-the-fixed-ratio).

* Store a block of 2,701 degree and transpose weights per corner, $e$ varying fastest. The last 125 are signed.
* In high comparisons follow these by 536 cap weights per $e$ endpoint, 88 signed edge weights per $Z$ endpoint, and 13 rectangle weights.
* Otherwise store a single shared 536-entry block if a cap is present, then 13 rectangle and 88 signed edge weights. Only `aY` appends two nonnegative weights, one per $e$ endpoint, on the conditional square at $(7,11,15,13,6)$.

Interpolate linearly in the auxiliary coordinates. The edge weights are independent of $e$, the cap weights independent of $Z$, the rectangle weights independent of both. For `bridge`, both the edge and cap weights are shared along $Z=e$. Thus the corrected expressions are affine in each auxiliary coordinate separately. The loss chords preserve this and dominate the convex losses.

As in the [point proof](../three-eighths/README.md#the-previously-obstructed-point), let $F$ be the scaled rectangle statistic, $R$ the weighted tests and $w_*$ the Bernstein interpolation of the **maximum** rectangle weight at each control. This bounds every interpolated rectangle weight. On each of 1,053 orbits at each corner check every degree $k+8$ Bernstein coefficient of the orbit average of

$$N^4[B-F-R-10^{-9}(1+w_*/N^4)].$$

Multiplication by $N^4$ clears all divisions by the side, and $N^4B$ has degree at most eight. The first implementation expands homogeneous products using column counts. The second recovers the coefficients from rational samples using row counts. Strict positivity and the sign checks give positivity everywhere on the closed pieces. Taking expectations gives $(B-T)(1+m/N^4)>10^{-9}(1+w_*/N^4)$ with $0\le m\le w_*$ by disjointness of the old rectangle events. Both programs check adjacency and endpoints, including the shared boundaries.

The search used floating point feasibility, corrections at interior nodes, subdivision and rounding. A fixed subtraction of $.0047$ in the deep comparison failed to give a witness near $.38275$. Keeping the actual cost $.0012(1+a)^4$ succeeded. A failed search does not establish infeasibility. The proof inputs are the integer weights. The search software and floating point output play no role in verification.

# Three eighths

Run `make three-eighths` in the repository root. The independent [reconstruction](reconstruct.py) uses the [integer weights](../five-sevenths/relaxation.json) without importing either prior checker. It partitions all 1,048,576 labeled arrays by adjacent swaps and sums over completions of each labeled event. Use `python3 -I -B intervals/three-eighths/reconstruct.py --exact` for full fractions.

At side $11/8$ and deficit $117/20000$, the separator on [page 24](../../docs/Wanless-Five-Sevenths.pdf#page=24) passes the specified constraints. Each label gets its orbit's weight. The floors of $10^{12}$ times the trace statistic, the least conditional square mean and the zero-pattern square mean are respectively 1043979075195, 1043955331858 and 1043991510153. The original 2,576 degree entries represent 2,514 symmetry classes. A positive probability for every orbit and the strict mean gap exclude a certificate with the original signs. The tests are indexed by the original program. They do not exhaust all consequences of sampling.

## Two additional necessary conditions

1. Condition on the orientation and the first two sampled rows and all five column indices. With $p=8/11$, the conditional expectation of $(p-D_{31})(p-D_{42})$ is nonnegative by the degree caps and independence of the two fresh row indices. Multiply by any indicator on the old two-by-five array. The witness fails for 374 of 1024 labeled events, in 31 of 112 symmetry classes for distinct marked columns. The event with old rows `10111` and `10000` gives a mean with floor −37965715 after scaling by $10^{18}$.
2. Condition on the orientation and the four row indices. Write $h_i$ for the probability of column word $i$ with the first row in the low bit. Fresh columns are conditionally independent. For any words $a,b,c,x,y$,

   $$\mathbb E[h_a h_b h_c(h_x-h_y)^2]\ge 0.$$

   This is a linear inequality on three exact labeled arrays. For $(a,b,c,x,y)=(7,11,15,13,6)$ their zero-based orbit indices in the witness are 1045, 929 and 1022. The per-label weights satisfy $z_{1045}+z_{929}-2z_{1022}<0$. This test needs neither a degree cap nor a fixed global square mean.

Both arguments allow repeated sampled vertices. Excluding a single distribution does not prove the trace bound. A sufficient test must exclude every putative violating graph.

## The previously obstructed point

Adding just the second test at the displayed words suffices. At $N=11/8$ and $e=117/20000$ the new bound is

$$T < B-10^{-9},\qquad B=1069/1024-2e^2-8e^3/3=1.043876333629.$$

This holds for binary matrices with all row and column degrees at most one, in units of the vertex mass, without a kernel cap. It is a single point in the deficit parameter.

The [integer certificate](point.json) appends one weight to 2,701 degree and transpose weights, 13 rectangle weights and 88 fresh-edge weights in [the existing order](../five-sevenths/law.py). We found the extra term by minimizing the signed sum of three per-label weights over all choices of the old three words and the fresh pair. A linear feasibility search then included it with positive coefficient $25744534329/10^8$. Only the integer vector is needed for verification.

Let $F=N^4 D_{11}D_{12}D_{21}D_{22}$ and $R$ be the weighted tests from [page 5](../../docs/Wanless-Five-Sevenths.pdf#page=5) plus the new test. Write $w$ for the maximum rectangle weight and $m$ for the sum of those weights times the respective old-event probabilities. The old representative events are disjoint, so $0\le m\le w$. Both [column](point.py) and [row](pointrow.py) enumeration give strictly positive orbit averages for

$$B-F-R-10^{-9}(1+w/N^4).$$

The corrected minimum multiplied by $10^{12}$ has floor 9908111. Taking expectations gives $(B-T)(1+m/N^4)>10^{-9}(1+w/N^4)$, proving the claim. The extra test uses the event at each of $(x,x)$ and $(y,y)$ once and the mixed event twice with negative sign. Its multiplier is nonnegative. The original obstruction still applies to the original tests.

## Uniform comparisons at the fixed ratio

For every binary square with normalized degrees at most one put $T=\operatorname{tr}((AA^\top)^2)$ using vertex masses in all sums, $e=N-|A|$ and $K=AA^\top A$. The following certificates give $T<B-10^{-9}$ under the indicated hypotheses. All decimal endpoints are exact. Put $H=2093/1024$ and $R=1069/1024$.

| Witness | Side $N$ | Deficit $e$ | Additional hypothesis | $B$ |
|---|---|---|---|---|
| [first](first.json) | $19/8$ | $[.03,.085]$ | $K\le1-Z$, $0\le Z\le .1$ | $H-2.25Ze$ |
| [second](second.json) | $19/8$ | $[.085,.332]$ | same | $H-2.25Ze$ |
| [low](low.json) | $19/8$ | $[0,.03]$ | $K\le.97$ | $H-.063e$ |
| [near](near.json) | $11/8$ | $[.00585,.007]$ | none | $R-.015e$ |
| [middle](middle.json) | $11/8$ | $[.007,.012]$ | none | $R-.025e$ |
| [far](far.json) | $11/8$ | $[.012,.06]$ | none | $R-.13e$ |

[Column counts](bounds.py) and [row counts](checkrows.py) independently verify 16,848 orbit inequalities each. They give the same minima at all 16 corners. The smallest corrected mean times $10^{12}$ has floor 202230. Only the near case adds the conditional column square. It uses the same three orbit coefficients as the point certificate.

All weights are integers divided by $10^8$. Each corner has a 2,701-entry degree and transpose block, with $e$ varying fastest. The wide cases have two 536-entry cap blocks indexed by $e$, two 88-entry edge blocks indexed by $Z$ and one 13-entry rectangle block. Other cases have a single cap block if applicable, a rectangle block and an edge block, in that order. The near case appends two square weights indexed by $e$.

Interpolate the weights linearly along each indicated coordinate. The cap weights are independent of $Z$ and the fresh-edge weights of $e$. The rectangle weights are constant. Thus the corrected orbit expressions are affine in each variable separately and positivity extends from the corners. The expectation argument is the same as at the point. An initial single box over the large deficits did not yield a certificate in the search. Subdivision at $.085$ succeeded.

## Smaller degree and equality

The [terminal comparison at side 8/3](../../docs/thirds-terminal.md) uses four further certificates. The bound includes zero deficit and a verified rank calculation identifying the equality distribution. The same command checks both implementations.

### Independent reconstruction of the sharp equality calculation

[The model audit](model_audit.py) imports no other project module. It enumerates all labeled arrays in reverse column order, constructs test events by assigning their free bits, and counts the four-row samples of the eight-vertex model before drawing its five columns. This identifies the support without reading an orbit list. With normalization appended, the 361 supported columns have rank 361 modulo 65,537. The positive minimum floors at the two endpoints are 9,998,563 and 9,994,152, respectively. The extra column-square expansion also recovers the three labeled-orbit coefficients used in the point test.

Run `python3 -I -B intervals/three-eighths/model_audit.py` from the repository root with NumPy installed. The `make replay` target includes it in the pinned Python environment. The existing two proof checkers in `make three-eighths` still require only the standard library.

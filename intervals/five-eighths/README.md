# Comparison certificates for the interval from three fifths to five eighths

[Sampling law](../../docs/half-cut.md#4-the-exact-comparisons) · [Test definitions](../half-cut/tests.json) · [Signed removal](../../docs/hole-slope.md#extension-through-one-eighth)

**Statements for review.** Give each vertex mass equal to the reciprocal of the degree parameter. For a binary square $M$ of side mass $N$ let $T$ denote its normalized fourth trace, $K=MM^\top M$ its integrated kernel and $e=N-|M|$ its deficiency. Assume that all line degrees are at most one and that $K\le1-z$ on all pairs. Each row below proves $T<B$ throughout its stated domain. All decimals are rational. Whenever the cost in a row is quadratic, use its affine chord on that row at fixed $x$ or $w$. This increases the cost, hence proving the comparison for the chord suffices.

## Child

For $1/3\le w\le2/5$ put
$$
 P(w)=(1-w)^4+w^4+(1-2w)^4+(3w-1)^4.
$$

| Case | $N$ | $e$ | $z$ | $B$ | Segments | Positive coefficients | Floor |
|---|---|---|---|---|---:|---:|---:|
| whole | $3-w$ | $0$ | $1/8$ | $2+P$ | 36 | 69,120 | 5,456,832,141 |
| outside | $2-w$ | $u\in[w/10,1/8]$ | $u$ | $1+P-7u^2/4$ | 8 | 30,720 | 2,919,832,694 |

Take a degree-one optimizer on side $3-w$. Its trace is at least $2+P$. Indeed the [subtraction construction](../../docs/coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) starts from one complete unit and then one plus the score with lengths $1,1-w$. The four shorter lengths used are $1-w,w,1-2w,3w-1$. The last is between zero and $1-2w$. Stop whenever a length vanishes.

Let $u$ be the missing mass of a heaviest whole unit. Padding neighborhoods gives $K\le1-u$. The first comparison therefore forces $u<1/8$. After deleting the unit, regularity gives $e=u$, and $K\le1-u$ still holds. The [signed price](../../docs/hole-slope.md#extension-through-one-eighth) gives remaining trace at least $1+P-7u^2/4$. The second comparison now gives
$$
 \boxed{u<w/10.}
$$
This argument does not require that the optimizer have a complete component.

## Parent

For $3/5\le x\le5/8$ put
$$
 \ell(x)=x^4+(1-x)^4+(2x-1)^4+(2-3x)^4+(5x-3)^4 .
$$
Take $B=N-x+\ell-\mathrm{cost}$. Let $W$ be the integral of squared shortages on both shores combined. Only `move` requires the additional hypothesis $W/2\le1.125e-.00225$.

| Case | $N$ | $e$ | $z$ | Cost | Segments | Positive coefficients | Floor |
|---|---|---|---|---|---:|---:|---:|
| top | $2+x$ | $[0,.45]$ | $1/8$ | $7ze/4$ | 25 | 96,000 | 3,929,878,114 |
| broad | $1+x$ | $[.08,.45]$ | $[0,1/8]$ | $7ze/4$ | 8 | 61,440 | 769,549,140 |
| middle | $1+x$ | $[.04,.08]$ | $0$ | $7e^2/4$ | 2 | 7,680 | 4,335,235,529 |
| tail | $1+x$ | $[.013,.04]$ | $0$ | $7e^2/4$ | 4 | 15,360 | 2,937,323,312 |
| fixed | $1+x$ | $[.005,.013]$ | $0$ | $7e^2/4$ | 46 | 176,640 | 254,278,208 |
| move | $1+x$ | $[.0045,.013]$ | $0$ | $7e^2/4$ | 42 | 161,280 | 137,326,755 |

The last two ranges deliberately overlap. One tests a prescribed size. The other allows a smaller target by charging for a change of size. In the numerical search a single comparison starting at $.0045$ without the moment test did not certify the whole interval. This failure is only about that search.

## Exact reproduction

Run `make eighth-comparisons` using the Python standard library. The [expansion](expand.py), [interpolation](interpolate.py) and [independent finite differences](../../checks/cut_audit/newton.py) check the same **618,240 strictly positive coefficients on 171 segments**. Each Floor column gives the floor of $10^{12}$ times the least coefficient of the normalized orbit mean below. The [negative controls](negative.py) change temporary copies of the witnesses. Each program must reject two missing endpoints, one zeroed vector, one sign reversal and omission or doubling of the extra moment coefficient.

Use the linked sampling law with replacement and a fair transposition. Let $F$ be $N^4$ times the indicator of an all-ones rectangle on the first two rows and columns. Under $T\ge B$ all tests in the law have nonnegative expectation, with zero expectation for the signed edge tests. For `move` add the test
$$
 1.125e-.00225-(N-2N^2U_{00}+N^3U_{00}U_{01}).
$$
The parenthesis has expectation $W/2$ by conditioning on the first row and the orientation. If $R$ denotes the weighted tests, the witnesses give a strictly positive mean of $N^4(B-F-R)$ on each of the 192 orbits. This contradicts $\mathbb E F=T\ge B$.

Concatenate JSON in filename order for each case. Use `[knot,[[index,numerator],...]]`, with denominator $10^{10}$, zero-based indices, omitted coefficients zero and negative weights allowed only on the edge tests. Follow the [ordered layout](../quotient-two/README.md#exact-reproduction) with one outside piece instead of four. In particular `whole` has one block of 426 degree weights followed by 102 kernel, 26 edge and six rectangle weights. In `outside` use two degree blocks in increasing $u$ order, with all other blocks shared. For parent rows, take degree blocks for every $(e,z)$ corner with $e$ varying fastest, kernel blocks per $e$ endpoint, edge blocks per $z$ endpoint and one shared rectangle block. The final shared weight at index 1088 in `move` prices the moment.

At fixed $x$ or $w$ interpolate weights affinely in the indicated coordinates. The weights for tests depending on $u$ are independent of $u$ in `outside`. The corresponding independence holds separately for $e,z$ in the parent rows. Thus the residual for the chord is separately affine and it suffices to check the corners. At each corner interpolate the weights linearly between successive knots. After clearing denominators by $N^4$ the resulting degree is at most nine. Expansion homogenizes ordinary powers and interpolation reconstructs the same Bernstein coefficients from ten rational samples. Positivity of every coefficient proves positivity throughout each segment. No optimizer or numerical tolerance enters either proof.

## Independent internal review

Two fresh internal reviewers examined the child and parent proofs separately. Each reconstructed the corresponding coefficients directly from the JSON. The child review used finite differences, and the parent review used products of homogeneous factors. Both recovered the minima above. The reviews found no invalidating error. They rely on the mathematical interpretation of the tests and the cited analytic bounds.

The third program combines those checks in a single finite-difference implementation. It generates all 192 orbits from adjacent column swaps and transposition and counts the 65,536 labeled outcomes. It rechecks the old and fresh draw positions, block offsets, endpoints, and all 42,178 nonzero weights including 1,708 negative edge multipliers. It imports no earlier verification code.

Specifically, for segment coordinate $s$, write $P(s)$ for the orbit mean of the cleared residual. Calculate $(1+t)^9P(t/(1+t))$ at the ten integers from zero through nine. Its coefficient of $t^j$ is $\binom9j$ times the Bernstein coefficient of $P$ at index $j$. The Newton difference matrix is verified on all ten monomials. This gives 99,840 positive child coefficients and 518,400 positive parent coefficients. The three checks use the same witnesses. All three reject all six modifications.

## Mixed pair

The separate [comparison for a potential companion](../../docs/mixed-pair.md) also uses this sampling law. It is not needed for the proof through five eighths. Run `make mixed-pair`.

For $1/22\le p\le3/8$ let $N=2-p$, $h=\min(p/5,.02)$, $a=p+h$, $0\le e\le.41$ and $0\le z\le.16$. The case `mixed` proves
$$
 T<1+h+(1-a)^4+a^4+3h(1-h)^2-.15(p-.3025)_+-2.64ez .
$$
As above the line degrees are bounded by one, deficiency is $e$, and the kernel on all pairs is bounded by $1-z$. The extra linear term uses slack on the last part of the interval. Both $.10$ and $.3025$ must be knots. The expression is separately affine in $e,z$, with the kernel weights independent of $z$ and the edge weights independent of $e$. Use the corner order of `broad`, with no moment term. At each knot the available indices are 0–1703 for degree, 1704–1907 for kernel, 1908–1959 for edge and 1960–1965 for rectangle tests.

The files `mixed-*.json` contain 11,644 nonzero weights, including 381 negative edge prices. The three programs check the same 322,560 strictly positive coefficients on 42 segments with scaled minimum floor 3,770,171,047. The edge price is the only type that may be negative. Omitting the kernel dependence while charging the full linear deletion cost did not give the desired margin in the initial search. This failure was specific to that relaxation and target.

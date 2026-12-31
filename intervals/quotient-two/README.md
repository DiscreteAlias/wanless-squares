# Two comparisons for the child of quotient two and five for the parent

[Sampling law](../../docs/half-cut.md#4-the-exact-comparisons) · [Deletion bound](../../docs/hole-slope.md#extension-through-one-eighth) · [Test definitions](../half-cut/tests.json)

**Certificate statements for review.** Use vertex mass equal to the reciprocal of the degree parameter. Take a binary square of normalized side $N$ with line degrees at most one, deficiency $e=N-|M|$ and three-walk kernel $K=MM^\top M\le1-z$ on all pairs. Write $T=\int_M K$. In every row below the conclusion is **$T<B$**. Numerical constants are rational. Rates given by a concave quadratic in $e$ or $u$ use its affine chord over the specified range for $B$. Proving the result for the chord proves it for the quadratic.

## Child

Let $1/22\le w\le1/3$. Put
$$
 H=\min(.61w,.027+.40w,.119),\qquad
 L=1+(1-w)^4+2w^4,\quad V=(.31w+H)/2 .
$$
In `whole` take $N=3-w$, $e=0$, $z=H$, $B=1+L$. In the four pieces of the outside comparison take $N=2-w$, $e=z=u$, $B$ the chord of $L-7u^2/4$ for fixed $w$.

| Case | Range of $u$ | Segments | Positive coefficients | Floor |
|---|---|---:|---:|---:|
| whole | — | 161 | 309,120 | 434,461,498 |
| first | $[.14w,.225w]$ | 41 | 157,440 | 607,973,707 |
| second | $[.225w,.31w]$ | 36 | 138,240 | 123,904,803 |
| third | $[.31w,V]$ | 43 | 165,120 | 337,697,633 |
| fourth | $[V,H]$ | 64 | 245,760 | 1,039,894,969 |

Each grid includes both changes of formula $9/70,23/100$. We have $.31w<H$ throughout. **Consequence.** In a regular matrix of side $3-w$ with $T\ge1+L$, a heaviest whole unit has missing mass $u<.14w$. Indeed, padding neighborhoods gives $K\le1-u$ everywhere. So `whole` forces $u<H\le.119$. The signed deletion bound now applies at $t=h=u$. The surviving square has $e=u$, $K\le1-u$ and trace at least $L-7u^2/4$. The next four rows rule out $u\ge.14w$. The same $u$ determines the cost, the kernel cap and the edge count.

## Parent

Let $.51\le x\le.60$. Set $\ell=x^4+(1-x)^4+2(2x-1)^4$ and take $B=N-x+\ell-\mathrm{cost}$, replacing a quadratic cost by its chord at the two endpoints of that row. For `move` only, impose the additional hypothesis $W/2\le1.125e-.002$, where $W$ is the integral of squared line shortages over both shores together.

| Case | $N$ | $e$ | $z$ | Cost | Segments | Positive coefficients | Floor |
|---|---|---|---|---|---:|---:|---:|
| top | $2+x$ | $[0,.442]$ | $.125$ | $7ze/4$ | 52 | 199,680 | 808,719,757 |
| broad | $1+x$ | $[.08,.442]$ | $[0,.125]$ | $7ze/4$ | 19 | 145,920 | 555,160,807 |
| middle | $1+x$ | $[.04,.08]$ | $0$ | $7e^2/4$ | 11 | 42,240 | 2,694,966,567 |
| tail | $1+x$ | $[.013,.04]$ | $0$ | $7e^2/4$ | 32 | 122,880 | 251,215,358 |
| move | $1+x$ | $[.004,.013]$ | $0$ | $7e^2/4$ | 47 | 180,480 | 111,516,604 |

## Exact reproduction

Run `make quotient-two` with the Python standard library. The entries called Floor are the floors of $10^{12}$ times the least Bernstein coefficient in the corresponding comparison. The two implementations check the **same** 1,706,880 coefficients on 506 segments.

Sample the four rows and columns with replacement and a fair transposition as in the linked sampling law. With its $F$ and weighted tests $R$, check the uniform mean of $N^4(B-F-R)$ on every orbit. The extra test in `move` is
$$
 1.125e-.002-(N-2N^2U_{00}+N^3U_{00}U_{01}).
$$
Its expectation is $1.125e-.002-W/2$ by conditioning on the orientation and the first row. Thus all tests have nonnegative expectation, with equality on signed tests, under the hypotheses and $T\ge B$. Strict positivity of the mean on every orbit contradicts this since $\mathbb E F=T$.

Concatenate files in filename order for each case. A row is `[knot,[[index,numerator],...]]` with zero-based indices, denominator $10^{10}$ and omitted weights zero. Use the linked test order. Only edge tests take signed weights.

* In `whole` use one block each of 426 degree, 102 kernel, 26 edge and six rectangle weights.
* In the four outside pieces use 426 degree weights per $u$ endpoint in increasing order, followed by single shared blocks of 102 kernel, 26 edge and six rectangle weights. Interpolate the degree weights affinely in $u$. Kernel and edge tests both depend on $u$.
* In each parent row use 426 degree weights per $(e,z)$ corner, in increasing order with $e$ varying fastest. Use 102 kernel weights per $e$ endpoint, 26 edge weights per $z$ endpoint and six shared rectangle weights. In `move` append one shared nonnegative weight at index 1088. Use affine interpolation in each indicated coordinate.

For fixed $w$ or $x$ the residual is separately affine in the remaining parameters. Tests depending on a parameter use weights independent of that parameter. It suffices to check the corners. At these corners interpolate the weights linearly between successive knots in $w$ or $x$. After clearing denominators by $N^4$, the scalar factors have degree at most eight, hence the residual has degree at most nine. All degree-nine Bernstein coefficients are strictly positive, including both endpoints of every segment. The basis is nonnegative and sums to one.

[Expansion](expand.py) uses the earlier orbit completion counts and ordinary powers, then raises the degree to eight before combining the linear weights. [Interpolation](interpolate.py) scores the 65,536 labeled words and reconstructs all ten coefficients from values at ten rational nodes. The computations need no optimizer. They share the conditional test definitions and do not verify the analytic packing and cut arguments.

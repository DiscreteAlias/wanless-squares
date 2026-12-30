# Disconnection throughout an interval around one half

[Cost of concentration](supplier-loss.md) · [Exclusion of small cuts](concentration.md) · [Exact inputs and both replays](../intervals/half-cut/) · [Interval guide](intervals.md)

**Computer-assisted theorem for review.** Let $A$ be the binary matrix of a simple $d$-regular bipartite graph with $n=qd+r$ vertices per shore. Assume $q\ge2$, $d>0$ and
$$
 \boxed{\frac{9}{20}\le x=\frac rd\le\frac{51}{100}.}
$$
Every four-cycle maximizer has exactly $q-1$ components $K_{d,d}$. The remaining component is the bipartite complement of any degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice works. In particular the side outside complete components is $b=d+r<2d$. The maximum ordinary fourth trace is
$$
 \mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r),
 \qquad \max C_4=\frac{\mathcal M(n,d)-nd(2d-1)}4.
$$

This gives a separate verification route through part of the range in the historical drafts. It uses no missing numerical tables. There is no bound on the quotient or the denominator of $x$. We use a comparison on **subregular** matrices to force a cut with fewer than $.006d^2$ edges crossing in each direction. Changing the cut then deals with the possibility that almost all the shortage on a line came from a single earlier group.

## 1. A feasible trace

Give vertices mass $1/d$ and integrate over all summed indices. Write $N$ for side mass, $|M|$ for edge mass, $e=N-|M|$ for deficiency, $K=MM^\top M$ and $T=\int_M K$ for trace divided by $d^4$. Thus $T$ counts ordered rectangles with repetition. All decimals denote exact rationals. Put
$$
 \ell(x)=
 \begin{cases}
 2x^4+x(1-2x)^3-(1-2x)^4/2 & x\le1/2,\\
 x^4+(1-x)^4+(2x-1)^4 & x\ge1/2 .
 \end{cases}
$$
The formulas agree at $1/2$. An optimizer has $T\ge q+\ell(x)$. To see this, take $q-1$ complete units and complement a degree-$x$ construction on side $1+x$. Complementation replaces the constant singular contribution $x^4$ by one. The [Euclidean construction](Wanless-Third.pdf#page=2) in degree $t>0$ on side $a\ge t$ gives at least $at^3-t^4/2$ by its deficit bound. It also gives at least $\lfloor a/t\rfloor t^4+(a\bmod t)^4$ by the same recurrence with $f(u)\le u$.

* On the left take two complete $x$-blocks, then complement degree $t=1-2x$ on side $1-x=x+t$. This gives the first expression, including $t=0$ by the empty construction.
* On the right take one complete $x$-block, then complement degree $1-x$ on side one. There are two units of this degree with remainder $2x-1$ in the Euclidean bound.

Thus $D=x-\ell(x)\le.385$. On the left $x-2x^4$ is increasing up to $1/2$ and the additional term in $\ell$ is nonnegative. On the right $x^4+(1-x)^4\ge1/8$.

## 2. A signed estimate for removal

Delete a heaviest whole unit square with its rows and columns. Let $t$ denote its missing mass, $h$ the signed increment in $e$ and $E$ the trace removed beyond one. We use the sharpening on [pp. 2–3 of Variable](earlier/Wanless-Variable.pdf#page=2), with the proof and a new check given here. For $0\le t\le1/8$,
$$
 E\le 2t(1+t)h,\qquad E\le2(1-t)h. \tag{1}
$$

Use [the quarter-removal expansion](quarter-removal.md#1-reduction-to-a-scalar-problem) including its notation $a,b$ for hole degrees, $r,s$ for their crossing ratios, $m_b=\max(t,b)$, and $L$ for the scalar subtracted from $2(1-t)h$ under the hole integral. Use $c(a)=1-a$ above $1/2$ in place of $(1+t)(1-a)$. Add $a/4$ to $R(a,b)$ when both $a,b\le1/4$ and apply the transposed rule too. In detail, the new lower bound for the scalar is
$$
\begin{aligned}
 L={}&2(1-a)(1-b)+2ab-\min(t,ab)\\
 &+2r c(a)[R(a,b)-2t+sab]+2s c(b)[R(b,a)-2t+rab].
\end{aligned}
$$
Here $c(a)=1$ on low lines $a\le1/2$. To justify the improvement on those lines, at each exterior column of degree $g$ into the square keep all the integrated common-neighbor slack for $g\ge1/2$, half otherwise. This is a choice for the whole column in the [fixed-column average](one-below.md#2-the-first-deletion). On a crossing edge in row $i$ average over its row holes with degree $b$ at the other end. Compared to the previous low bound the saving inside that average is at least
$$
 (1-2a)(1-g-m_b)+\frac a2(g-b)\mathbf 1_{g\ge1/2}.
$$
Both terms are nonnegative since a swap gives $g\le1-m_b$. For $a,b\le1/4$ the first term alone is at least $1/8$ when $g<1/2$. Otherwise the expression is decreasing in $g$ and at $g=1-m_b$ is at least $a/4$. The adjusted weight on high lines still just mixes valid upper bounds.

It remains to show $L\ge0$ and $L\ge(2-4t-2t^2)(r+s-1)$. Each difference is separately affine in the ratios, so check the four corners. Here is the scalar argument.

* At $(0,0)$ the base is nonnegative. With only $r=1$, for $a\le1/2$ the lower bound is $2-2ab-4t$. Above $1/2$ use the base bound $2(1-a)(1-b)+ab\ge1-a$ and $R\ge0$. The other orientation follows by exchange.
* With both ratios one and both degrees low the lower bound is
  $2-8t+5ab+2(1-2a)m_b+2(1-2b)m_a$, plus $(a+b)/2$ if $a,b\le1/4$. In this last case use both maxima at least $t$. Otherwise take $a=\max(a,b)>1/4$ and use $m_a-t\ge a/2$ to get at least $2-4t+3ab+(a-b)/2$.
* If $a\le1/2<b$ the lower bound is $2-4t+2(1-b)[R(b,a)+ab-2t]$. Up to $b=2/3$ use $R(b,a)\ge b/2$. Above it use $R(b,a)=1-b$ and complete the square to get at least $2-4t-2t^2$.
* If both are high put $u=1-a,v=1-b$. Use $\min(t,ab)\le t$ and $R(a,b)\ge ub$ and transpose to obtain $2-t-4t(u+v)$. This suffices when $u+v\le3/4$. Otherwise $u,v>1/4$, and $R(a,b)-ub=\min(u,a/2)v\ge v/4$. Together with the transpose this gains at least $uv\ge(u+v-1/2)/2\ge4t(u+v-3/4)$.

Integrating and using $h=\int_H(r+s-1)$ proves (1). The [scalar replay](../intervals/half-cut/removal.py) also checks all 25 boxes cut at $0,t,1/4,1/2,2/3,1$ on each degree. It replaces the minimum by $t$ for two high degrees and by $ab$ elsewhere. In the mixed case above $2/3$ with both ratios one it subtracts the nonnegative square $2(1-b-t)^2$ first, exchanging sides if necessary. On mapping each degree interval affinely from $[0,1]$ and setting $t=w/8$, the result has degree at most two in each variable. The 2,700 tensor Bernstein coefficients are nonnegative.

## 3. Two different sizes of deficient square

Remove $q-2$ heaviest whole units, leaving side $2+x$. In any prefix put $Z=\max t$ over its deletions, zero initially, and $S=\sum E$. Each earlier deletion implies the current cap $K\le1-t$ by restriction and padding the two neighborhoods to whole units. Thus $K\le1-Z$. We claim
$$
 Z\le.112,\qquad S\le 2Z(1+Z)e\le e/4.
$$
Indeed the initial claim is immediate. Before each of these deletions $N\ge3+x$ and
$$
 N-D-S\le T\le(1-t)(N-e).
$$
Since $S\le e/4$, the left bound is positive and $t\le D/N\le.385/3.45<.112$. At this new prefix price **every** increment with the new maximum $Z$. For $h\ge0$ use the first bound of (1). For $h<0$ the second gives the same upper bound because $2(1-t)>2Z(1+Z)$. Adding gives the claim by telescoping from zero. Whenever the claim holds and $N\ge1+x$,
$$
 (1-Z-2Z(1+Z))e\le D-NZ,\qquad e\le D,
$$
since $N\ge(3+2Z)D$ and the coefficient is positive.

We now use the following **strict comparisons** for binary square matrices with degrees at most one, deficiency $e$ and entrywise cap $K\le1-z$. On each indicated box $T<B$, where $B=N-x+\ell(x)-\text{cost}$. Write $P(e)=2e^2+16e^3/3$ and let $P_{a,b}$ be the affine chord through its values at the two endpoints of the indicated deficiency interval $[a,b]$.

| Witness | $x$ | $N$ | $e$ | $z$ | Cost |
|---|---|---|---|---|---|
| high | $[.45,.51]$ | $2+x$ | $[0,.395]$ | $.105$ | $e/4$ |
| middle | $[.45,.51]$ | $1+x$ | $[.03,.395]$ | $[0,.105]$ | $2.21ze$ |
| near | $[.45,.50]$ | $1+x$ | $[.006,.03]$ | $0$ | $P_{a,b}(e)$ |
| early | $[.50,.51]$ | $1+x$ | $[.006,.01]$ | $0$ | $P_{a,b}(e)$ |
| late | $[.50,.51]$ | $1+x$ | $[.01,.03]$ | $0$ | $P_{a,b}(e)$ |

The proof by exact certificates follows in Section 4. Apply **high** at $N=2+x$. Since $T\ge2+\ell-e/4$, some kernel entry must exceed $.895$. Padding its neighborhoods shows the next heaviest unit has $t<.105$. This includes $q=2$, when the earlier prefix is empty. The heaviest masses cannot increase under deletion, so all preceding $t$ were at most this one. Delete this last unit. The argument with (1) still gives $e\le D$ and now $S\le2.21Ze$ with $Z<.105$.

At side $1+x$ we have $T\ge1+\ell-S$. The **middle** comparison at $z=Z$ excludes $e\ge.03$. The [history bound (1)](deficiency-growth.md) gives $S\le P(e)$ after normalization, even if deficiency fell in earlier steps. Since $P$ is convex, the other three comparisons with $z=0$ exclude $e\in[.006,.03]$. This gives $e<.006$.

## 4. The exact comparisons

Independently choose a fair orientation $M$ or $M^\top$, then sample four rows and four columns independently, uniformly and **with replacement**. A word has bit $i+4j$ for the entry $U_{ij}$, indices starting at zero. There are 192 orbits of the 65,536 words under permuting rows, permuting columns and transposing. The resulting probability law is constant on each orbit. Let $F=N^4$ times the indicator that the first two rows and columns form an all-ones rectangle. Then $\mathbb E F=T$.

Suppose $T\ge B$. Write $H$ for the indicator of an exact pattern in the first $h$ rows and $w$ columns. Use the following tests, each of nonnegative expectation except that the third has expectation exactly zero, so either sign is allowed. In each case condition on the orientation and the **indices** in the old rectangle.

1. **Degree.** Use $H(1/N-U)$, or $H(1/N-U)(1/N-V)$. For $(h,w)=(4,3)$ use one old row with the fresh column. For $(4,2)$ use two old rows, possibly the same, with distinct fresh column draws. For $(3,3)$ use an old row with the fresh column and the fresh row with an old column. Each conditional mean is at most $1/N$ and the two fresh experiments in a product are independent.
2. **Kernel.** For $h=w=3$ and $i,j<3$ use $H[(1-z)/N^2-U_{i3}U_{3j}U_{33}]$. The conditional mean of the product is the kernel at the two indicated old lines divided by $N^2$.
3. **Edge count.** For $h=w=3$ use $H[(N-e)/N^2-U_{33}]$. The last cell is independent of the old pattern.
4. **Rectangle.** For $h=w=2$ use $H[\prod_{i,j\ge2}U_{ij}-B/N^4]$. The new rectangle has all ones with probability $T/N^4$.

Let $R$ be the weighted sum of these tests. The witnesses give, on **every** orbit, strict positivity of the uniform average of
$$
 N^4(B-F-R). \tag{2}
$$
Taking expectations would give $T<B$, a contradiction.

### Witness format and interpolation

[tests.json](../intervals/half-cut/tests.json) lists 426 degree tests as `[h,w,pattern,first_bit_mask,second_bit_mask_or_zero]`, 102 kernel tests as `[pattern,i,j]`, 26 edge patterns and six rectangle patterns. The remaining JSON files have one row per knot, `[x,[[index,numerator],...]]`. Indices start at zero and the denominator is $10^9$. Omitted weights are zero. Only the edge-count block may have negative weights. The blocks in order are

* 426 degree weights for each corner, traversing $z$ in increasing order and within that $e$ in increasing order,
* 102 kernel weights per $e$ endpoint, shared across $z$,
* 26 edge weights per $z$ endpoint, shared across $e$,
* six rectangle weights shared throughout.

At fixed $x$ interpolate the weights affinely in each of $e,z$, with a single $z$ value used directly. The degree tests depend on neither parameter. The kernel and edge tests only depend on the parameter **not** used in their weights. The rectangle tests involve $B$, separately affine in $e,z$. Thus (2) is separately affine there, and it suffices to check the corners.

Between consecutive $x$ knots interpolate all weights linearly. Each list includes $1/2$, so $\ell$ is a polynomial on each segment. The multiplier $N^4$ clears every denominator involving $x$. The degree in $x$ is at most nine. In segment coordinate $s\in[0,1]$ write the orbit average in the basis $\binom9j(1-s)^{9-j}s^j$, $0\le j\le9$. This basis is nonnegative and sums to one. Both programs check **every coefficient**, including the endpoints. No assertion about floating-point optimization or about checking a finite grid of ratios is needed.

| Witness | Segments | Coefficients | Floor of $10^{12}$ times the smallest coefficient of (2) |
|---|---:|---:|---:|
| high | 11 | 42,240 | 17,608,270,561 |
| middle | 6 | 46,080 | 247,640,630 |
| near | 10 | 38,400 | 341,160,211 |
| early | 25 | 96,000 | 19,567,392 |
| late | 12 | 46,080 | 147,908,341 |

Run `make half-cut`. [verify.py](../intervals/half-cut/verify.py) generates permutations and counts completions of partial words. It expands homogeneous products in $1-s,s$ with exact integer scaling. [replay.py](../intervals/half-cut/replay.py) assigns every labeled word to a canonical orbit and scores the tests by counting the fresh hits. It evaluates the polynomial at ten rational nodes and recovers all coefficients by exact inversion. It shares the witnesses and the mathematical model with the first program. This checks the numerical proof. The interpretation of the tests, the analytic estimates and the passage to graph structure still require mathematical review.

## 5. Equality and scope

The deficiency $e$ of the final square counts the crossing mass from its rows into the deleted columns, and regularity gives the same mass in reverse. The second result of the [small-cut proof](concentration.md) applies. Thus a cut with zero crossings exists at sizes $q-1,1+x$. Additivity and optimality force equality in the trace cap on the first square, hence $q-1$ complete units. The second square must maximize at its own size and cannot split, since two components would require at least two units on each shore. Complementation proves the formula and the converse.

The stronger supplier-distribution bound in Section 2 of the [loss proof](supplier-loss.md) is useful at other ratios. The small-cut argument here can drop that additional saving. In particular this proof does not establish that the distribution bound is necessary. It proves the full component conclusion in the displayed interval and leaves general $b<3d$, general disconnection and the sharp connected loss open. A next test is whether the comparison on side $1+x$ can use the distribution bound to accommodate larger final deficiencies.

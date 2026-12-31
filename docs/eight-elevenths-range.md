# Complete components through eight elevenths

[Joint repair](joint-seven-tenths.md) · [Sampling inequalities and padding](../intervals/joint-seven/) · [Last cut checks](../intervals/joint-seven/cut.py) · [Previous interval](connected-thirds.md)

**Computer-assisted theorem for review.** Let $n=qd+r$ for integers $q\ge2$, $d>0$, $0<r/d\le8/11$. Every simple $d$-regular bipartite graph on $n$ vertices per shore maximizing the number of four-cycles consists of $q-1$ components $K_{d,d}$ and the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice works. At $r=0$ all $q$ components are complete.

The [previous argument](connected-thirds.md) reaches $2/3$ and [paired transfer](paired-transfer.md) covers $[5/7,8/11]$. Here we prove the whole intervening interval, directly for a maximizer. The two outer intervals have complete numerical inputs in this repository. For the middle interval the only uses of the historical Uniform and Five Sevenths comparisons are identified below and in the joint repair. No missing historical comparison is assumed.

## 1. Force a small cut

Put $x=r/d$, $k=q-1$. Use vertex mass $1/d$, fourth trace $T=\Phi/d^4$ and $G$ as in [joint repair](joint-seven-tenths.md). An optimizer has $T\ge q+G(x)\ge q+\ell(x)$. Use the three closed bands below. The last column is the uniform lower bound on the linear price needed in Section 3.

| Band | $x$ | $\eta$ | $L$ |
|---|---|---:|---:|
| A | $[2/3,9/13]$ | .0021 | −.055 |
| B | $[9/13,7/10]$ | .00055 | −.080 |
| C | $[7/10,5/7]$ | .001 | −.055 |

With $s_0=1-x,\ t_0=3x-2$, use
$$
 \ell=x^4+2s_0^4+2t_0^4+
 \begin{cases}t_0^4&\text{A or B},\\ (s_0-2t_0)^4&\text{C}.\end{cases}
$$
Indeed after subtracting $x$ and twice $s_0$ in the [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x), the pair is $s_0,t_0$. In A and B, $s_0\ge3t_0$. In C, $2t_0\le s_0\le3t_0$. Stop on reaching zero. The concave $D=x-\ell$ is bounded by $.45,.445,.4434$ respectively, using the tangent at $.68$ in A and the left endpoints in B and C.

Delete $q-2$ successive heaviest whole units. Let $Z$ be the greatest missing mass so far, initially zero, and $e=N-|M|$ on the side $N$ that remains. On $N=2+x$ the [prefix bounds](hole-slope.md#extension-through-one-eighth) give
$$
 Z\le1/8,\quad e\le D,\quad K_M\le1-Z,\qquad
 T(M)\ge N-D-1.75\min(Ze,e^2).
$$
Here $D/(3+x)<1/8,\ 1+x>2.75D,\ 2D<1$. In C we have the sharper $Z\le D/(3+x)<.12$ by the same proof. The bounds with $Z\le1/8$ persist to $N=1+x$ if the last deletion also misses at most $1/8$.

One useful exclusion applies on either side $N=j+x$. The squared singular values of $M$ lie in $[0,1]$ by the line bounds and sum to $N-e$, so
$$
 T(M)\le j+(x-e)^2 .
$$
This contradicts the lower bound if $e$ is at least $.27,.33,.26$ respectively. Indeed $\ell-7e/32-(x-e)^2$ increases with $e\le D$. At the stated threshold it increases in $x$ on the band and is positive at the left endpoint. See [prefix.py](../intervals/joint-seven/prefix.py).

**Band A.** On $2+x$, if the next heaviest unit misses at least $1/8$, padding both neighborhoods at a kernel entry gives $K_M\le1-1/8$. This contradicts [`top`](../intervals/joint-seven/). Delete that unit. On $1+x$ the preceding spectral bound gives $e<.27$. With $z=Z$, use `broad`, `midlo` and `midhi`. For $e\in[.205,.215]$ use `left` and `right` outside $.04<Z<.07$. Inside that range the prefix price improves to $1.70Z$ by [the smaller slope](hole-slope.md), also for signed increments. Use `center` up to $.689$ and the [preceding-matrix comparison](../intervals/joint-seven/#the-part-outside-the-center-row) from $.689$ through $9/13$. This proves $e<.08$ throughout.

Apply `middle` and `tail` with $z=0$ and the quadratic cost to force $e<.013$. If $e\ge\eta$, `move` gives $W>2.23e-\eta$, where $W$ is the sum of integrated squared shortages on the last square. As in the [sorted-prefix argument](connected-thirds.md#1-a-small-cut-with-a-charge-for-moving-lines), sort the two shortage lists in decreasing order and move their common prefix where the sum exceeds $1.23$. Its mass is at most $2e/1.23<x$. This gives a matched cut of sizes $k+p,1+v$ with $p+v=x$, and crossing mass $c$ each way satisfying $c+.23p\le2.23e-W<\eta$. If $e<\eta$ the deleted union itself works.

**Bands B and C.** Use the parent rows alone from [Uniform, p. 3](Wanless-Uniform.pdf#page=3) and [Five Sevenths, p. 4](Wanless-Five-Sevenths.pdf#page=4). Their respective benchmarks are exactly the $\ell$ above. On $2+x$ we have already proved $e<.33,.26$. Use `high` in B and `highB`, `highC` in C at the current $Z$, since $1.75Ze\le2.25Ze$. This gives $e<.02$. Use `low` with $1.75e^2\le.042e$ to force the next heaviest unit to miss less than .024. Delete it. Now $e<.044$. Use `res` with $1.75e^2\le.1e$ to get $e<.0007,.0015$, respectively. Finally `sub` in B and `sub1000` in C allow costs $.00145e,.0031e$, respectively. Thus $e<\eta$ and the deleted union works.

In all bands minimize over **all** such matched whole-line cuts with nonnegative $p,v$. Then
$$
 \boxed{c+.23p<\eta.} \tag{1}
$$

## 2. Growth and simultaneous savings

At the minimizer let $P$ denote the first square, $D_1$ the second, $X,Y$ the two crossings in reading order. If $p=c=0$ skip to Section 5. Otherwise $d\ge3$ by (1) and integrality. By (1) we have $p<.010$ and $.657<v\le5/7$.

For any $p>0$,
$$
 G(x)-G(v)\ge4v(2v-1)p . \tag{2}
$$
Indeed a degree-$v$ maximizer on side $1+v$ has a complete $v$-block by the [previous theorem](connected-thirds.md) at quotient two and ratio $1/v-1\in[.4,.523]$. Enlarge that complete block to side $x$ and add $pd$ disjoint perfect matchings on the outside unit, available by regularity of its complement. On this unit the original kernel is at least $v(2v-1)$ everywhere by intersecting two neighborhoods. The tangent gain there proves (2), since the increase $x^4-v^4$ in the complete block cancels when defining $G$.

Let $f,g$ be shortages of $D_1$, $\alpha,\beta$ those of $P$, and $W=\int f^2+\int g^2$. We claim
$$
 \frac{T(D_1)-1-G(x)+p^3}4
 \le -L c+2.59c^2+(.61-.5) W, \tag{3}
$$
strictly when $p>0$.

* If $p\le.8c$, then $v\ge x-.8\eta/1.184$, hence $v\ge.665,.691,.698$ in A, B, C respectively. Use the corresponding row of [joint repair](joint-seven-tenths.md), including [its extension](joint-seven-tenths.md#5-extension-down-to-665) in A. On each row $1-v-v^2+\sigma\ge L$ and $1-v/2-.065\le.61$. At $p>0$ the growth in (2) strictly exceeds $p^3$.
* If $p>.8c$, use just the [Gram bound (2)](repair-thirds.md#1-recovering-a-quadratic-term). Its derivation uses $v\ge1/2$ and $v\le1$ and holds throughout the current range. Its prices are $1-v-v^2$, $2.5+(v/(1+v))^2/2<2.59$ and $1-v/2-v^2/(2(1+v))<.61$, the last including .5 from crossings. The gap $L-(1-v-v^2)$ is at most $.117,.110,.170$ in A, B, C. But $.8[v(2v-1)-p^2/4]$ strictly exceeds these respective numbers by $v\ge x-\eta/.23$. Now (2) pays this gap even after reserving $p^3/4$.

Thus both cases give (3) with the same constants. The child theorem in (2) only uses ratios covered before this extension.

## 3. Group the first square and exclude positive movement

Let $a,b,F,H$ be the maxima of $\alpha,\beta,f,g$. Minimizing (1) gives
$$
 a+F,\ b+H\le1,\quad F+H\le1.23,\quad a+b\le.77\quad(p>0\text{ for the last bound}).
$$
Use a row swap, a column swap, enlargement by one row and column, or shrinking by one of each. A common entry in the latter moves can only reduce the cost.

Set $\gamma=.907,\ \omega=.61,\ A_1(t)=t-v(t-v)_+/2,\ A_0(t)=A_1(t)-t/2$. Combine (3) with the [supplier expansion](supplier-loss.md#1-an-exact-loss-inside-the-crossing-terms), dropping nonpositive terms. With $C=k+p-T(P)$ this gives
$$
 C\le p-p^3+4[-Lc+3.60c^2+\int_X A_0(\alpha)+\int_Y A_0(\beta)+\omega W] .
$$
Here $2.59+1<3.60$. The preliminary caps on the two pairs of charges are $\max(A_0(a),\omega H)$ and $\max(A_0(b),\omega F)$. They sum to at most .80 and each is at most .61 by $A_0(1)\le.398$, $A_0(t)\le t/2$ and the move bounds. Raise them to sum .80 in $[.19,.61]$. Pair charges at cap $M$ by $y+z\le M+yz/M$ and integrate the product on all pairs. This costs at most $.61(1/.19+1/.61)c^2/2<2.11c^2$ for $c>0$, with zero cost if $c=0$. Hence
$$
 C\le p+4(.80-L+5.71c)c\le p+4c<\eta/.23<.010.
$$

Use the [grouping and diagonal estimate (3)](concentration.md#grouping-the-earlier-lines) on $P$. This gives $k$ paired labels with internal crossing mass $I$, $s=c+I\le C$ and each line preferring its own label to each other label. Use the first choice of charges in [the line estimate (4)](concentration.md#2-charging-the-lines). Substituting (3) here for the remainder estimate gives
$$
 (1+L)c+I\le\mathcal R+1.10(p+s)s+.5I^2+3.60c^2, \tag{4}
$$
strict for $p>0$. The $p^3$ in (3) cancels the diagonal cube. Here $\mathcal R$ has exterior charges $A_1(\alpha),\omega g$ and their transposes, and the internal brackets of that line estimate.

Suppose $p>0$. Final exterior caps replace $A_0$ by $A_1$. Each is at most .755 by $A_1(.77)<.751$. The sum is at most $\gamma$ by the move bounds and
$$
 A_1(t)+\omega(1-t)\le A_1(1)=1-v(1-v)/2\le44/49<.898.
$$
Indeed the slope after $v$ is positive. Raise both to sum $\gamma$ within $[.15,.755]$. This costs at most $.61(1/.15+1/.755)c^2\le4.90c^2$ in the product estimate. Each internal bracket is bounded by the total outgoing degree of its line, and by $(1+.77)/2=.885$ by preference. Pair the two brackets on internal crossings at this cap. Writing $g_0=1+L-\gamma$ gives the strict requirement
$$
 g_0 c+.115 I<[1.10(p+s)+.5I+s/.885]s+8.50c^2 .
$$
The right minus the left is convex in $s=c+I\in[c,p+4c]$.

* At $s=c$ the right side is at most $10.74\eta c\le g_0c$ by (1).
* At $s=p+4c$, $c\le s/4$ and $p\le s$. The left side is at least $.089s$ since $g_0\ge.013$. The right side is at most $4.37s^2\le.089s$ since $s<\eta/.23$.

This rules out $p>0$.

## 4. Exclude a positive cut at integral size

Put $\rho=.89$, $\xi=(\gamma-\rho)/2=.0085$ and
$$
 u=\max(\xi,\omega F),\quad u'=\max(\xi,\omega H),\quad
 b_0=\gamma-u-u',\quad A_r=\gamma-u,\qquad A_c=\gamma-u'.
$$
Then $0\le b_0\le\rho$ by $F+H\le1.23$ and the floors. To apply [the integer-side estimate (5)](concentration.md#integer-first-side-p0), check the two pointwise hypotheses with
$$
 A_*(t)=A_1(t)+(t-.78)_+(1-t)/(2t),
$$
where the correction is zero at zero. On its support $(t-.78)(1-t)\le vt(t-v)$ because $v<.78$ and $.657(.78)>.22$. Hence $A_*(t)\le t$. Also the correction is at most $\rho-\sqrt{.78}<.007$, so the mixed bound above gives $A_*(t)+\max(\xi,\omega(1-t))\le.898+.0085<\gamma$.

If $c>0$, set $j=I/c\in[0,3]$. On each consecutive interval $[h,H_0]$ of the mesh $0,.45,.89$ for $b_0$, put
$$
 m=\max(.297,h+\xi),\quad n_0=\gamma+h-m,\qquad S=1/m+1/n_0,\quad P_0=1/(mn_0).
$$
Both $A_r,A_c$ are at least $m$ and their sum is at least $\gamma+h$, giving reciprocal sum and product bounds $S,P_0$. In the cited estimate use $J_r\le c/A_r+I/\rho$ and its transpose. Substitution in (4) and division by $c$ give
$$
\begin{aligned}
 g_0+.11j\le\eta\big[&
 (2.17H_0+1.10)(1+j)^2+.5j^2+3.60\\
 &+(1.04H_0(1+j)+.61)(S+2j/\rho)\\
 &+\rho(P_0+Sj/\rho+j^2/\rho^2)\big].
\end{aligned}
$$
At both endpoints $j=0,3$ the left exceeds the right by more than .0042 for both mesh intervals in every band. Convexity of the right side gives the contradiction throughout. This proves $c=p=0$.

## 5. Equality and consequences

The two squares now optimize separately. On the integral first square the trace is at most $k$ by bounding each squared overlap of rows by the overlap. Equality forces every overlap to be zero or one, giving $k$ complete components. The second square has trace at most $1+G(x)$ and is connected because its side is below two. Both bounds hold with equality together by the initial construction. Complementation of this last square preserves all optimizers. Thus in ordinary trace units
$$
 \mathcal M(qd+r,d)=qd^4-r^4+\mathcal M(d+r,r).
$$
Combining with the two adjacent intervals proves the stated theorem.

**Three successive steps.** For $2/3\le x\le5/7$ put $s=d-r,\ t=3r-2d$. We have $d+r=2r+s$ with $s/r\in[2/5,1/2]$, then $d=3s+t$ with $t/s\in[0,1/2]$. Both further steps are covered. Therefore
$$
 \mathcal M(qd+r,d)=qd^4+r^4+2s^4-t^4+\mathcal M(s+t,t) .
$$
Use $\mathcal M(s,0)=0$. At each step adjoining the specified complete components and complementing the last square recovers every winner in both directions.

**At seven tenths.** For $d=10m,r=7m$ the last problem has degree $m$ on side $4m$, forcing four complete components. The maximum trace is $(10000q+2566)m^4$, uniquely attained up to relabeling. The maximum number of four-cycles is $[(10000q+2566)m^4-nd(2d-1)]/4$, giving 4,359 at $m=1,q=2$. The [construction check](../intervals/joint-seven/endpoint.py) counts the overlaps directly.

**All orders through degree 29.** For $1\le d\le29$ any remainder above $8/11$ in ratio has $1\le d-r<3d/11<8$. The [first six shortfalls](shortfall-six.md#4-equality-and-the-small-degrees) and [seventh shortfall](shortfall-seven.md) therefore cover the rest. By induction the Euclidean construction is unique up to independent permutations of each shore, at every side $n\ge d$. Indeed divisibility forces complete blocks, and at a positive remainder the last component complements to degree $r<d$. At quotient one take the complement on the whole side directly. This gives the exact recursion $F(n,d)=\lfloor n/d\rfloor d^4+F(d,n\bmod d)$ with $F(n,0)=0$. The first pair outside this particular union of ratio and shortfall ranges is $d=30,r=22$.

**Remaining range.** With [the near-one theorem](twenty-two.md), the remaining open interval for uniform coverage is $(8/11,21/22)$. A connected optimizer with side at least $2d$ must now have side strictly greater than $30d/11$. If the union of all noncomplete components has side $b\ge3d$, then $b>41d/11$. Both follow by optimality at their own order. For [a possible mixed pair](mixed-pair.md) the larger side $(k-1)+(1-p)$ in normalized units has $k-1\ge2$, so $p<3/11$. Full disconnection at every remainder, the unrestricted reduction of $b$ below $3d$, and a sharp general connected loss remain open.

Run `make joint-seven` for the new calculations and `make intervals` for the integrated replay. The coefficient checks share witness files. The deductions about all orders also use the displayed analytic arguments and earlier theorems. This result awaits external review. The Lean proof in this repository concerns degree six.

# Complete components through a remainder ratio of 51/100

[Signed removal](hole-slope.md) · [Sampling law](half-cut.md#4-the-exact-comparisons) · [Exact witnesses](../intervals/coupled/)

**Computer-assisted theorem for review.** Let $n=qd+r$ with $q\ge2$, $d>0$ and $0<r/d\le51/100$. Every simple $d$-regular bipartite graph maximizing the number of four-cycles among graphs with $n$ vertices per shore consists of exactly $q-1$ complete components $K_{d,d}$ and the bipartite complement of any degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice works. At $r=0$ there are $q$ complete components.

The new arguments cover $[1/3,3/8]$ and $[2/5,9/20]$. The [assembly](#8-assembly-and-limits) lists the other inputs. The key is to use the same squared line shortages in both the trace comparison and the choice of a cheaper cut. A second use of this statistic at smaller degree pays for changing the size of the cut. This is a mathematical argument with exact numerical certificates. External review and a general Lean formalization remain open.

**Setting.** Write $n=qd+r$, $x=r/d$, with $q\ge2$, $d>0$. We consider a four-cycle maximizer among simple $d$-regular bipartite graphs with $n$ vertices per shore. Give each vertex mass $1/d$. Write $T$ for the fourth trace divided by $d^4$. On a square of side mass $N$ put $e=N-|M|$, where $|M|$ is edge mass, and $K=MM^\top M$ with all products integrated. Put $1+G(y)$ equal to the best normalized trace at degree one on side $1+y$ on the original grid. By complementation $G(y)=\mathcal M(d+yd,yd)/d^4-y^4$. All decimals are rational.

We treat
$$
 J=[1/3,3/8],\qquad K_1=[2/5,3/7],\qquad K_2=[3/7,9/20].
$$

## 1. Forcing a nearly complete unit on side $2+x$

Write
$$
\ell(x)=2x^4+
\begin{cases}
 (1-2x)^4+2(3x-1)^4& x\in J,\\
 2(1-2x)^4+(5x-2)^4& x\in K_1,\\
 3(1-2x)^4& x\in K_2.
\end{cases}
$$
Then $T\ge q+G(x)\ge q+\ell(x)$. Take $q-1$ complete units and the optimal remainder. For the last inequality, the [Euclidean construction](paired-transfer.md#1-the-comparison-score) for $G(x)$ starts with the lengths $1,x$. Add the fourth power of the shorter length to the score, subtract the shorter length from the longer one, then reorder and continue. This follows by removing a complete block at the smaller degree and complementing on the remaining side when needed. The first two terms are $x^4$ each. With lengths $x,1-2x$ the displayed terms follow by continuing and dropping nonnegative terms. Let $D=x-\ell(x)$. Then $D\le.38$ and $D/(3+x)<.108$, since $x-2x^4$ and $.892x-2x^4$ increase up to $.45$.

Delete $q-2$ heaviest whole units successively, keeping the complementary square each time. In each prefix write $Z$ for the largest missing mass $t$ of the deleted units and $S$ for the total trace removed beyond one per deletion, both initially zero. We have
$$
 Z\le.108,\qquad S\le1.70Ze,\qquad K\le1-Z,\qquad e\le D .
$$
Indeed before each such deletion $N\ge3+x$. By induction
$$
 N-D-1.70Ze\le T\le (1-t)(N-e).
$$
The last bound follows by padding neighborhoods to a unit on each shore. Rearrangement gives $t\le D/N$ since $1-1.70Z>D/N$. Now price **all** increments with the new maximum using the [signed lemma](hole-slope.md), and telescope. The kernel cap persists under restriction. At any such stage, even down to side $1+x$, we obtain
$$
 (1-2.70Z)e\le D-NZ,
$$
so $e\le D$ since $N\ge 2.70D$.

**Top comparison.** On side $2+x$ take any binary matrix with degree at most one on every line, $0\le e\le.38$, $K\le1-z$ and $.085\le z\le.108$. Then
$$ T<2+\ell(x)-1.70ze. $$
If the next heaviest square were missing at least $.085$, we could apply this with $z=\max(.085,Z)$, contrary to the lower bound. Thus this last unit has $t<.085$. The missing masses cannot decrease when the search is restricted to fewer lines. Deleting this unit therefore leaves $Z<.085$, $S\le1.70Ze$, $e\le D$ on side $1+x$. This works also for $q=2$.

### Checking the comparison

Use the four event families and the fair transposition in the [sampling law](half-cut.md#4-the-exact-comparisons), with exactly its [test list](../intervals/half-cut/tests.json). For a proposed lower bound $T\ge B$, let $F=N^4$ times the indicator of the first all-ones two-by-two square. The sample uses replacement. Each test has nonnegative expectation, except the signed edge tests which have zero expectation. On each of the 192 orbits the witnesses make the uniform mean of
$$
 N^4(B-F-R) \tag{1}
$$
strictly positive, with $R$ the weighted sum of tests. This contradicts $T\ge B$.

The numerical files concatenate in filename order for each case. Each row is `[knot,[[index,numerator],...]]` with omitted weights zero and denominator $10^{10}$. Use 426 degree weights per $(e,z)$ corner with $e$ varying fastest, 102 kernel weights per $e$ endpoint, 26 signed edge weights per $z$ endpoint, and six rectangle weights shared throughout. Interpolate weights affinely in their indicated parameters. A test depending on $z$ uses weights independent of $z$, and likewise for $e$. Thus (1) is separately affine in both at any fixed $x$.

Interpolate all weights linearly between consecutive knots within each interval, never across the gap $(3/8,2/5)$. After clearing denominators in (1) the polynomial degree in $x$ is at most nine. The [checker](../intervals/coupled/prove.py) counts completions, expands ordinary powers in the segment coordinate $s$, then raises each $s^j$ to homogeneous degree eight by $(1-s+s)^{8-j}$ before incorporating the linear weights. It checks all ten Bernstein coefficients at degree nine on each orbit at every corner. Their positivity proves the strict comparison everywhere. The `top` certificate has 63 segments and 483,840 coefficients. The floor of $10^{12}$ times the least coefficient is 2,753,549,931.

This first comparison alone gives no prescribed cut of size $d^2/1000$. The question at side $1+x$ is how much deficiency can remain and how much of it can be removed by moving lines.

## 2. The supplier distribution at side $1+x$

Let $A$ denote the square just before the last deletion, $D_0$ the square just after it. On either shore of a current square let each shortage be one minus its line degree. In $D_0$ the row and column shortages $f,g$ have integral $e$ each. They measure supplies from **all** deleted groups. Put
$$
 W(D_0)=\int f^2+\int g^2 .
$$
Define $W(A)$ analogously. On surviving lines write $l$ for the old shortage and $j$ for supply from the last group. On summing over both shores,
$$
 W(D_0)=W(A)-\int_{\rm removed}l^2+
 \int_{\rm surviving}j^2+2\int_{\rm surviving} lj. \tag{2}
$$
Here the old shortages on the removed lines are taken before deletion. In particular the last term counts the overlap with earlier suppliers on each surviving line. We carry the **total** through the argument. We need no assumption of independence of suppliers, nor a separate estimate of each group's contribution. The top comparison supplies a common cost and a cap for the second one. We do not assert a joint probability law for two independently chosen sample words.

For a fair orientation and independent draws with replacement put
$$
 M_2=N-2N^2 U_{00}+N^3 U_{00}U_{01}.
$$
Then $\mathbb E M_2=W/2$ by conditioning on the first row. In particular we cannot use one distribution to bound the trace and a different one to minimize the cost of moving concentrated lines.

### Three further comparisons

For $K\le1-z$ on side $1+x$ the following table gives hypotheses under which $T<1+\ell(x)-\mathrm{cost}$. Set $P(e)=2e^2+8e^3/3$. Use $P_{a,b}$ for its affine chord through the endpoints $a,b$ of the indicated deficiency interval.

| Case | Deficiency | $z$ | Cost | Extra hypothesis |
|---|---|---|---|---|
| broad | $[.04,.38]$ | $[0,.085]$ | $1.70ze$ | none |
| tail | $[.021,.04]$ | $0$ | $P_{a,b}(e)$ | none |
| move | $[.006,.021]$ | $0$ | $P_{a,b}(e)$ | $W/2\le1.15e-.003$ |

Use (1) with the same layout, a single $z$ coordinate for the last two cases, and in `move` a final shared nonnegative weight for $1.15e-.003-M_2$. This extra test has nonnegative expectation under the extra hypothesis. Its coefficient is independent of $e$. Thus separate affinity at fixed $x$ and degree at most nine after multiplying by $N^4$ and interpolating in $x$ still hold.

| Case | Segments | Positive coefficients | Floor in units of $10^{-12}$ |
|---|---:|---:|---:|
| broad | 44 | 337,920 | 192,656,382 |
| tail | 23 | 88,320 | 335,403,658 |
| move | 50 | 192,000 | 39,771,018 |

Use `make coupled`. The [second implementation](../intervals/coupled/interpolate.py) classifies all 65,536 labeled words, scores the fresh draws and inverts a rational evaluation matrix on ten nodes to check the same coefficients and minima. The arithmetic can be reproduced without the optimizer used to find the witnesses. Both implementations rely on the interpretation of the conditional tests above.

**Apply the bounds.** At $z=Z$ the first excludes $e\ge.04$. We also have the following history estimate for every prefix here.
$$
 S\le1.70e^2\le P(e).
$$
Indeed for consecutive deficiencies $b,c$ the old shortages on the deleted lines sum to $t-(c-b)\le2b$. Thus $t\le b+c$. On increases $E\le1.70t(c-b)\le1.70(c^2-b^2)$. On decreases $2(1-t)\ge1.784>1.70(b+c)$ since both deficiencies are at most $.38$, so the second signed estimate gives the same bound. Sum over all steps. The chords dominate $P$ by convexity. The other two comparisons now imply
$$
 e<.021,\qquad \text{and if } e\ge.006 \text{ then } W>2.30e-.006 .
$$

## 3. The cut with a charge for moving lines

Let $k=q-1$. Among all cuts with $k+p$ rows and columns on one side and $1+v$ on the other, in normalized units with $0\le p\le x$ and $v=x-p$, minimize $c+.30p$. Here $c$ counts crossing mass in one direction. The two directions agree by regularity. Then
$$
 \boxed{\min(c+.30p)<.006.} \tag{3}
$$
The original deleted union gives $c=e$, $p=0$, sufficient if $e<.006$. Otherwise sort $f,g$ separately in decreasing order on their shores. For either sorted step function $F$,
$$
 \int F^2\le\int_0^e F,
$$
by integrating $(\mathbf1_{[0,e]}-F)(F-F(e))\ge0$ and using $\int F=e$. This is an integral inequality even if $ed$ is not an integer. Thus
$$
 W-1.30e\le \int(f+g-1.30)_+ .
$$
Move the two prefixes where the sorted sum exceeds $1.30$ into the first side. These consist of whole paired lines, of mass $p\le2e/1.30<x$. The new charge is
$$
 e-\int(f+g-1.30)_+ - |D_0[\text{moved rows},\text{moved columns}]|
 \le 2.30e-W < .006 .
$$
Indeed the new outgoing edges are counted by $p$ less the moved row shortages and the common rectangle. The moved column shortages count the outgoing edges that cease to cross.

Estimate (3) allows movement, whereas the target $d^2/1000$ concerns a fixed-size cut. To return to fixed size we next compare $G(x)$ with $G(v)$ and use optimality. The argument does not require every deletion history in a general subregular matrix to meet the target.

## 4. Returning to the prescribed size

**Cut lemma.** For $1/3\le x\le.45$, suppose a maximizer satisfies (3). If for every grid increment $0<p<.02$ we have
$$
 G(x)-G(x-p)>p^3, \tag{4}
$$
then the minimizing cut has $p=c=0$.

Here is the extension of [the small-cut calculation](concentration.md#5-no-small-nonzero-cut-near-one-half). Use its notation and equations (2)–(5), with the first choice of charges, so $B=0$ there. The cut has $p<.02$, $47/150<v\le.45$. Hence $L=1-v-v^2\ge.3475$, $\omega=1-v/2<.844$. If $p$ or $c$ is positive then $d\ge3$ by integrality. Otherwise we are done.

Write $F=\max f,H=\max g$ on the second side at the minimizing cut and $a=\max\alpha,b=\max\beta$ on the first side. Swapping lines gives $a+F,b+H\le1$. Growing the first side by one row and column gives $F+H\le1.30$, since $v>0$. If $p>0$, shrinking gives $a+b\le.70$. In either move the common edge only helps. Set $\gamma=1.10$.

For the preliminary estimate use the paired exterior caps
$\max(a/2,\omega H),\max(b/2,\omega F)$.
For $p>0$ we may also use $\max(a,\omega H),\max(b,\omega F)$ in the final charge. In both cases the sum is at most $\gamma$ by the four choices of active arguments and the swap and move bounds. Each is at most $.844$. Raise them to sum $\gamma$ within $[.256,.844]$. On an edge use $y+z\le M+yz/M$ for charges in $[0,M]$. Products on each orientation integrate to at most $\omega c^2/2$ preliminarily and $\omega c^2$ for the full charge. For instance $\int_X\alpha g\le c^2$ by dropping the edge indicator. The reciprocal sum of the caps is at most $1/.256+1/.844$. The two error coefficients are thus at most $2.16$ and $4.30$ respectively.

Equation (2) of the cited proof gives the first-square deficit
$$
 C\le p+4(1.10-.3475+4.66c)c\le p+3.13c<.02.
$$
The last step uses (3). Its grouping now gives internal crossing mass $I$ with $s=c+I\le C$.

* For $p>0$ the internal brackets are at most $.85$ by preference and the shrinking bound. Their product contribution is at most $s^2/.85$ since each bracket is bounded by the line's total outgoing degree. With the full exterior caps, (4) here and equation (4) there yield
  $$
  .2475c+.15I < [1.10(p+s)+.5I+s/.85]s+6.80c^2\le .119s,
  $$
  impossible even if $s=0$.
* For $p=0$ we have $v=x\ge1/3$. Use $\rho=.82,\xi=.14$ in [the integer-side estimate](concentration.md#integer-first-side-p0). The two charge bounds $u,u'$ sum to at most $\gamma$ by $F+H\le1.30$ and $.14+.844<\gamma$. Thus $A_r,A_c\ge.256$ and $A_r+A_c\ge1.10$. Their reciprocal sum is at most $1/.256+1/.844<5.10$. Suppose $c>0$, put $j=I/c\in[0,2.13]$ and $U=5.10+2.44j$. Since $J_r\le c/A_r+I/.82$ and likewise for columns, $J_r+J_c\le cU$ and $J_rJ_c\le c^2U^2/4$. Equations (4) and (5) there would force
  $$
  .2475+.18j\le .006\big[(2.17(.82)+1.10)(1+j)^2+.5j^2+2.5
  +(.8528(1+j)+.844)U+.82U^2/4\big].
  $$
  At $0$ and $2.13$ the left exceeds the right by more than $.085$. Convexity of the right side excludes the whole interval.

This proves the lemma. The [rational checks](../intervals/coupled/charges.py) also enumerate 11,970 pairs of sorted lists on small grids for the move in Section 3.

At $p=c=0$ trace is additive. The side $k$ has trace at most $k$, with equality precisely for complete units by the singular value cap, or by pairwise row overlaps being zero or one. Optimality forces equality here and an optimum on the remaining side $1+x$, which cannot split. Thus there are exactly $q-1$ complete components. Complementation on the remainder gives the converse and the exact recurrence
$$
 \mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r).
$$

## 5. Where a smaller complete component suffices

Write $v=x-p$. If some degree-$vd$ optimizer at side $d+vd$ has a complete component, then $G(v)=\mathcal M(d,vd)/d^4$. The [fixed-side extension](cut-descent.md#3-a-fixed-side-comparison) gives $G(x)-G(v)\ge4v^2p^2+p^4>p^3$ since $v>47/150$.

Let $b_{\rm out}$ count the vertices on one shore outside complete components. First, this excludes **both** new intervals from the least degree of a counterexample to $b_{\rm out}<3d$ taken over all ratios. Indeed $d+vd>3vd$, so at smaller degree $vd$ there must be a complete component. The same conclusion holds for a least-degree counterexample to full disconnection. For an unconditional interval theorem one must also handle cases where the child's ratio lies outside the interval being proved.

**Reduction of $[2/5,9/20]$ to $J$.** Assuming the conclusion on $J$, induct on $d$ for $[2/5,9/20]$. If $v\ge.4$, the child has quotient three with remainder ratio $1/v-2$ in $[2/9,1/2]$. Apply the [one-third theorem](Wanless-Third.pdf), the conclusion on $J$, the [paired theorem](paired-transfer.md) on $[3/8,2/5]$, the induction hypothesis at the smaller degree on $[2/5,9/20]$, or the [half theorem](half-cut.md) as appropriate. There is no induction on the ratio.

If $v<.4$, then $.38<v<.4$. The [bridge calculation](paired-transfer.md#3-paying-for-movement-on-y) on the child at $z=1/v-2$ gives a heaviest $v$-square with missing mass below $.018v^2$. Its proof of that bound depends only on $v\in[3/8,2/5]$. The enlargement to $x$ remains legal since $v(1-x)-.018v^2>x^2$, even using $v\ge3/8$, $v\le2/5$ and $x\le.45$ separately. The same integral packing gives
$$
 \frac{G(x)-G(v)}p\ge
 \frac{4v^2}{1-v}\left[(1-2v)(3v-1)-.018(5v^2+x^2+(1-v)(x+v))\right]>.0051 .
$$
Indeed the bracket increases in $v$ by its derivative $5-12v-.018(8v+1-x)>0$ and decreases in $x$. Evaluate at $3/8,.45$. This proves (4) in this case. If $v\le1/3$ in the lower interval, the child has quotient four and remainder ratio $1/v-3<9/47$, so the one-third result suffices. This leaves only $1/3<v<3/8$ for the lower interval.

## 6. A smaller comparison with the same shortage statistic

Take $x\in J$ and $1/3<v=x-p<3/8$ with $0<p<.02$. Scale the degree-$vd$ problem on $d+vd$ lines per shore so its degree is one. Write
$$
 m=1/v,\quad w=3-m,\quad b=p/v,\quad a=1+b.
$$
The side is $1+m=4-w$, the ratio is $1-w$ and $0<b<.06$. If $w\le1/22$ use the [near-one result](twenty-two.md) and Section 5. Otherwise $1/22<w<1/3$.

Take an optimum $M$ in these units. Write $u$ for the missing mass in a heaviest whole unit. The construction with lengths $1,1-w$ gives
$$
 T(M)\ge3+(1-w)^4+2w^4>\tfrac78(4-w).
$$
Indeed with $y=1-w$ even $3+y^4+(1-y)^4-7(3+y)/8$ is increasing on $[2/3,1]$ with minimum $1/648$. Thus $u<1/8$ by the kernel cap. Delete this unit. On the outside square $A$ of side $m$,
$$
 e=u,\qquad K_A\le1-u,\qquad
 T(A)\ge B_0=2+(1-w)^4+2w^4-2u^2(1+u)
$$
by [the removal bound through one eighth](half-cut.md#2-a-signed-estimate-for-removal). In particular the cap applies to all pairs, including nonedges.

**Claim.** These conditions imply
$$
 \boxed{T(A)<m-(2m+4.25)u-.002+W(A).} \tag{5}
$$
Set $h=.16w$. Use the comparison (1) now with $N=m$ and $e=z=u$. At each fixed $w$, let $B$ be the chord of $B_0$ in $u$ on each row of the following table. Since $2u^2(1+u)$ is convex for $u\ge0$, $T(A)\ge B$ throughout.

| Case | Range of $u$ | Segments | Positive coefficients | Floor in units of $10^{-12}$ |
|---|---|---:|---:|---:|
| lower | $[0,h]$ | 71 | 272,640 | 1,910,932,230 |
| ramp | $[h,h+.014]$ | 277 | 1,063,680 | 3,116,720,793 |
| lowcap | $[h+.014,h+.027]$ | 211 | 810,240 | 1,131,224,634 |
| hic | $[h+.027,h+.042]$ | 154 | 591,360 | 1,173,349,691 |
| last | $[h+.042,.125]$ | 117 | 449,280 | 672,521,826 |

The last four rows give contradictions to $T(A)\ge B$ with no extra hypothesis. For `lower` put $t=m-(2m+4.25)u-.002$. Under the negation of (5), the additional test $F-t-2M_2$ has nonnegative expectation. This gives the contradiction also in the first row. The square observable and the two fresh columns in $M_2$ need not be independent of one another. Their individual expectations suffice.

Each row uses knots in $w$ from $1/22$ through $1/3$. The 426 degree weights are given at each of the two $u$ endpoints in increasing order. Both parameters now vary together, so use a **single** shared block of 102 kernel weights, 26 signed edge weights and six rectangle weights. The first row appends a shared nonnegative weight at index 986 for the new test. The weights use denominator $10^{10}$ as before. Thus the residual (1) is affine in $u$ for fixed $w$ on each piece, including the interpolated degree weights. At each endpoint $u$ is affine in $w$, so before the final interpolation of weights the cleared degree in $w$ is at most eight. The same two integer calculations verify every degree-nine coefficient. Using a single upper range in exploratory optimization did not give a certificate. Such a search failure does not establish impossibility.

## 7. Enlarging the child on the original grid

We prove (4) by enlarging $M$ to degree $a$. All steps use vertices of mass $1/(vd)$, so the new lines on each shore number exactly $pd$. Add them to the heaviest unit, filling all new pairs within it. Call the new matrix $U$. Counting spoiled rectangles gives
$$
 T(U)-T(M)\ge a^4-1-4(a^2-1)u.
$$
In fact each old hole spoils at most $a^2-1$ rectangles involving a new line for each of its four positions. Every old line outside this unit still needs increment $b$.

Write $f,g$ for the shortages in $A$. As $\int f=\int g=u$,
$$
 \int K_A=\int_A(1-f)(1-g)
 \ge m-u-(u-\int f^2)-(u-\int g^2)=m-3u+W(A).
$$
This is why the same $W$ in (5) is useful. It cancels without a bound on the largest individual shortage.

On zeros of $A$ use fractional entries $b/(m-1)$. The total weight at prices $K_A+a^2$ is
$$
 \frac{b}{m-1}\left[\int K_A-T(A)+a^2(m^2-m+u)\right].
$$
Trim rows and then columns to capacities $b$, losing at most $bu/(m-1)$ in each pass, at prices at most $1+a^2$. The integral bipartite flow theorem gives a packing of at least the trimmed weight with whole edges and line increments at most $b$.

Fill remaining row and column demands in pairs. If the pair is absent, add it. Otherwise there is an edge between the two opposite sets of nonneighbors in the outside square. Each such set has mass at least $m-a$. One set sends at least $m-a-u>a^2$ edge mass inside that square since the original shortages summed to $u$ and degrees have only increased. At most $a^2$ fits outside the other set. Delete the edge between the sets and insert the two absent edges. This preserves the intermediate degrees and fills the selected pair of demands.

Let $V$ be the **signed** change from $U$ due to packing and filling. For the fixed kernel $K_U$ we have $K_A\le K_U\le a^2$ on the outside square. If the packing mass is $l$, the deletion budget is $a^2(bm-l)$. Hence the tangent gain is at least the packing weight less $bma^2$, giving
$$
 \langle K_U,V\rangle\ge
 \frac{b}{m-1}\,[m-3u+W(A)-T(A)-(2+a^2)u].
$$

The following identity retains curvature even for signed changes. Norms use integrated squares.
$$
 T(U+V)-T(U)-4\langle K_U,V\rangle
 =2\|U^\top V\|_F^2+\|UV^\top+VU^\top+VV^\top\|_F^2.
$$
It follows by expanding the squared norm of the row Gram matrix. The integral of $U^\top V$ on pairs of outside columns equals $b(m-u)$ by the outside row increments. Its squared norm is therefore at least $b^2(1-u/m)^2$. This works for one new line as well as for many.

Now $G(v)/v^4=T(M)-1$ and $G(x)/v^4\ge T(U+V)-a^4$. Combining the estimates and (5),
$$
 \frac{G(x)-G(v)}{v^4}>
 \frac{4b}{m-1}\left[.002+\left(.25-(m+1)b-b^2\right)u\right]
 +2b^2(1-u/m)^2 .
$$
The coefficient of $u$ in the bracket is at least $.0064$. The quadratic term alone exceeds $mb^3=p^3/v^4$ since $m\ge8/3$, $u\le1/8$, $mb<.18$. This proves (4).

## 8. Assembly and limits

We can now finish $J$ without an induction hypothesis. For each smaller $v\le1/3$ use Section 5. For $v>1/3$ use the near-one case or Sections 6–7. Thus (4) holds on $J$. With (3) the cut lemma proves the component conclusion there. Section 5 now proves the same conclusion on $[2/5,9/20]$ by induction on the degree, using only smaller degrees in that interval and already established results elsewhere.

| Remainder ratio | Proof used in the union |
|---|---|
| $[0,1/3]$ | [One-third theorem](Wanless-Third.pdf) including the divisible case |
| $[1/3,3/8]$ | Sections 1–7 here |
| $[3/8,2/5]$ | [Paired transfer](paired-transfer.md) |
| $[2/5,9/20]$ | Sections 1–5 here after closing $J$ |
| $[9/20,51/100]$ | [Interval about one half](half-cut.md) |

The new comparisons use 4,289,280 strictly positive coefficients on 1,010 segments counted across the nine cases. The number refers to **one** replay. None of the missing historical Bridge or Path numerical tables enters this route. The `bridge` comparison of [paired transfer](../intervals/paired-transfer/) has its own available data.

The desired matched cut at sizes $(q-1)d,d+r$ therefore exists with **zero** crossings in this union, exceeding the requested accuracy of $d^2/1000$ at $q\ge3$. This concerns a maximizer. It gives no such guarantee for a general subregular matrix. A bound for every ratio remains open. In particular the proof does not decide $b_{\rm out}<3d$, $b_{\rm out}<2d$ or the sharp loss for requiring connectedness at unrestricted remainders.

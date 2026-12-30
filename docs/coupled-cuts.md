# Coupling the last two deletions through the line shortages

[Signed removal](hole-slope.md) · [Sampling law](half-cut.md#4-the-exact-comparisons) · [Exact witnesses](../intervals/coupled/)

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
Then $T\ge q+G(x)\ge q+\ell(x)$. Take $q-1$ complete units and the optimal remainder. For the last inequality, the [Euclidean construction](paired-transfer.md#1-the-comparison-score) for $G(x)$ starts with the lengths $1,x$. Add the fourth power of the shorter length and subtract it from the longer, then reorder and continue. Here the subtraction concerns the lengths. This follows by removing a complete block at the smaller degree and complementing on the remaining side when needed. The first two terms are $x^4$ each. With lengths $x,1-2x$ the displayed terms follow by continuing and dropping nonnegative terms. Let $D=x-\ell(x)$. Then $D\le.38$ and $D/(3+x)<.108$, since $x-2x^4$ and $.892x-2x^4$ increase up to $.45$.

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

**Apply the bounds.** At $z=Z$ the first excludes $e\ge.04$. For $e<.04$ we have $S\le P(e)$. Indeed let $V$ be the sum of the magnitudes of negative increments. By the two signed prices $S\le1.70Ze-1.45V$, so if $V\ge.05$ the result follows. Otherwise every intermediate deficiency is at most $.09$. For consecutive deficiencies $b,c$, the old shortages on the deleted lines sum to $t-(c-b)\le2b$. Thus $t\le b+c$. For increases use $1.70t\le2(b+c)(1+b+c)$ and
$$
 P(c)-P(b)-2(b+c)(1+b+c)(c-b)=2(c-b)^3/3.
$$
For decreases use $P'(.09)<2(1-t)$. Sum over all steps. The chords dominate $P$ by convexity. The other two comparisons now imply
$$
 e<.021,\qquad e\ge.006\quad\Longrightarrow\quad W>2.30e-.006
$$
where $e<.021$ holds unconditionally.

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

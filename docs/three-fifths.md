# Complete components through three fifths

[Growth at quotient two](quotient-growth.md) · [Exact comparisons](../intervals/quotient-two/) · [Earlier intervals](coupled-cuts.md#8-assembly-and-limits)

**Computer-assisted theorem for review.** Let $d>0$, $q\ge2$, $n=qd+r$, and $0<r/d\le3/5$. Every simple $d$-regular bipartite graph maximizing the number of four-cycles on $n$ vertices per shore has exactly $q-1$ components $K_{d,d}$. Its remaining component is the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice maximizes. When $r=0$ every maximizer is the union of $q$ complete components.

The [earlier assembly](coupled-cuts.md) covers $[0,51/100]$. Here we prove the conclusion on $[51/100,3/5]$. The main issue when changing the size of the cut is that the smaller degree can give **quotient two**. The [growth theorem](quotient-growth.md) handles it without an induction premise. Neither step of this union requires the missing historical Path or Bridge tables.

## 1. Finding a cut with a small charge

Let $x=r/d$ be in the new interval. Use vertex mass $1/d$ and degree one, and write $T$ for the normalized fourth trace. At fixed side and degree this has the same optimizers as the four-cycle count. Write $1+G(x)$ for the optimum on side $1+x$. Put
$$
 \ell=x^4+(1-x)^4+2(2x-1)^4,\qquad D=x-\ell\le.4416.
$$
Starting at a maximizer with $T\ge q+G(x)\ge q+\ell$, delete $q-2$ heaviest whole units in succession. Let $Z$ be the largest missing mass so far, initially zero, and $e$ the current side minus its edge mass. The [prefix estimate](hole-slope.md#extension-through-one-eighth) gives on the remaining square of side $N=2+x$
$$
 e\le D,\qquad Z\le1/8,\qquad K\le1-Z,\qquad
 T\ge N-D-\tfrac74\min(Z e,e^2).
$$
Here $K$ denotes the three-walk kernel. Suppose the next heaviest unit has missing mass $t\ge1/8$. Padding neighborhoods gives $K\le1-t\le1-1/8$. Apply [`top`](../intervals/quotient-two/README.md#parent) at $z=1/8$. It gives $T<2+\ell-7e/32$, a contradiction. Thus $t<1/8$, and the prefix estimate applies through this last deletion too. This includes $q=2$ with an empty initial prefix.

On side $1+x$ use the same lower bound with the updated $e,Z,N$. The [four remaining comparisons](../intervals/quotient-two/README.md#parent) give the following consequences.

1. At $z=Z$, `broad` excludes $.08\le e\le.442$.
2. At $z=0$, `middle` and `tail` exclude $.013\le e\le.08$, using the quadratic cost $7e^2/4$.
3. Write $f,g$ for the shortages in the surviving square and $W=\int f^2+\int g^2$. If $.004\le e<.013$, `move` forces $W>2.25e-.004$ with the same quadratic cost.

Let $k=q-1$. For a cut into squares of sizes $k+p,1+v$ with $p+v=x$, $p,v\ge0$, let $c$ count edges crossing in one direction in normalized units. By regularity both directions agree. Use whole lines throughout. We obtain
$$
 \boxed{\min(c+p/4)<.004.} \tag{1}
$$
Indeed the deleted union has $p=0$, $c=e$, sufficient if $e<.004$. Otherwise sort $f,g$ decreasingly on their respective shores. For either sorted function $h$, $\int h^2\le\int_0^e h$ by integrating $(\mathbf1_{[0,e]}-h)(h-h(e))\ge0$ and using $\int h=e$. The common prefix where $f+g>1.25$ consists of whole pairs of lines, of mass $p\le2e/1.25<x$. Move those pairs into the first side. Each moved row adds its old surviving degree to the outgoing mass, less edges to the moved columns. The moved column shortages cease to cross. Thus
$$
 c+p/4\le e-\int(f+g-1.25)_+\le2.25e-W<.004.
$$

## 2. Charges at a minimizing cut

Fix a minimizer in (1). Then $p<.016$, $.494<v\le.60$. If $p>0$ the [growth theorem](quotient-growth.md) gives $G(x)-G(v)>p^3$. Otherwise the difference vanishes. If $p=c=0$, proceed to Section 4. In the remaining cases $d\ge3$ by integrality of $pd$ and $cd^2$.

Use the [cut notation and estimates (2)–(5)](concentration.md#1-cut-notation-and-the-prior-trace) with the first choice of charges ($B=0$ there). In particular $P$ is the first square, $C=k+p-T(P)$, $\alpha,\beta$ are shortages in $P$, and $f,g$ now refer to the second square at this minimizing cut. Write
$$
 a=\max\alpha,\quad b=\max\beta,\quad F=\max f,\quad H=\max g,
 \quad L=1-v-v^2\ge.04,\quad\omega=1-v/2<.753.
$$
Swapping lines on the same shore gives $a+F,b+H\le1$. Growing the first square by a pair of lines gives $F+H\le1.25$ since $v>0$. If $p>0$, shrinking it gives $a+b\le.75$. The common edge of the moved pair can only reduce the resulting charge.

Use $\gamma=.945$ and set
$$
 A_1(t)=t-v(t-v)_+/2,\qquad A_0(t)=A_1(t)-t/2.
$$
In the preliminary bound, cap the two terms on each exterior edge by a common number for its orientation. The two numbers are
$$
 \max(A_0(a),\omega H),\qquad \max(A_0(b),\omega F).
$$
For the final charge when $p>0$ use $A_1$ in place of $A_0$. In each case the sum is at most $\gamma$. To see this, both functions increase. Two $A_0$ terms sum to at most $.76$ since $A_0(1)\le.38$, and two $A_1$ terms sum to at most $.75$ when $p>0$. Two terms from the second square sum to at most $1.25(.753)<\gamma$. The mixed choices use the swaps and
$$
 A_1(t)+\omega(1-t)\le1-v(1-v)/2\le.88.
$$
Each cap is at most $.753$. Raise them to sum $\gamma$ within $[.192,.753]$. For charges in $[0,M]$, use $y+z\le M+yz/M$. The products on each orientation integrate to at most $\omega c^2/2$ preliminarily and $\omega c^2$ finally by dropping the edge indicator and using $A_0(t)\le t/2,\ A_1(t)\le t$. The reciprocal sum of the caps is at most $1/.192+1/.753$. Hence the respective error coefficients are at most $2.47$ and $4.93$.

Equation (2) in the cited proof gives
$$
 C\le p+4(.945-.04+4.97c)c\le p+3.70c<.016.
$$
Apply its [grouping argument](concentration.md#grouping-the-earlier-lines). There are $k$ paired groups with internal crossing mass $I$ in $P$ satisfying $s=c+I\le C$. Every line prefers its own label to each other individual label in $P$.

## 3. Excluding a nonzero minimum

**Positive movement.** For $p>0$ the internal bracket in [the line charge](concentration.md#2-charging-the-lines) is at most $(1+\alpha_i)/2\le.875$ by preference, and also at most the total outgoing degree of that line. The same holds on columns. Use the product inequality on each internal crossing at cap $.875$. The product error integrates to at most $s^2/.875$. With the full exterior caps, (4) of that proof and strict growth give
$$
 .095c+.125I<
 [1.10(p+s)+.5I+s/.875]s+7.43c^2\le .092s.
$$
The upper bound uses $s,p\le.016$ and $c\le.004$. This is impossible, including when $s=0$.

**No movement.** Let $p=0$. Then $v=x\ge.51$ and $\omega\le.745$. We justify [the integer-side estimate (5)](concentration.md#integer-first-side-p0) at the smaller $\gamma=.945$. Take $\rho=.82$, $\xi=(\gamma-\rho)/2=.0625$, $u=\max(\xi,\omega F)$, $u'=\max(\xi,\omega H)$. Then $u+u'\le\gamma$ by $F+H\le1.25$ and $\xi+.745<\gamma$. Thus $0\le b_0=\gamma-u-u'\le\rho$.

The function $A_*(t)$ of that estimate is unchanged. Its correction to $A_1$ is at most $.02$, and $A_*\le t$ by the same scalar bound for $\rho=.82$. It is increasing, since above $.64$ its derivative is $(1-v)/2+.32/t^2>0$. Thus $A_*\le A_*(1)\le.88$. It follows that
$$
 A_*(t)+\max(\xi,\omega(1-t))\le\max(.88+\xi,.88+.02)<\gamma.
$$
These are the needed charge and sign conditions. Indeed with $A_r=\gamma-u,A_c=\gamma-u'$ the swap bounds give $A_*(\alpha_i)\le A_r$ and $A_*(\beta_j)\le A_c$. The rest of the derivation of (5) uses the nonnegative coefficients $b_0,\rho-b_0$ and the same grouping.

Now $A_r,A_c\ge.20$, $A_r+A_c\ge.945$. Their reciprocal sum is at most $1/.20+1/.745<6.35$ and their reciprocal product is at most $1/(.20\cdot.745)<6.72$. Assume $c>0$ and put $j=I/c\in[0,2.70]$. The integrals $J_r,J_c$ of that proof satisfy $J_r\le c/A_r+I/\rho$ and its transpose, hence
$$
 J_r+J_c\le c(6.35+2j/\rho),\qquad
 J_rJ_c\le c^2(6.72+6.35j/\rho+j^2/\rho^2).
$$
Combining (4) and (5) there would require
$$
\begin{aligned}
 .095+.18j\le .004\big[&
 (2.17\rho+1.10)(1+j)^2+.5j^2+2.5\\
 &+(1.04\rho(1+j)+.745)(6.35+2j/\rho)\\
 &+\rho(6.72+6.35j/\rho+j^2/\rho^2)\big].
\end{aligned}
$$
At $0$ and $2.70$ the left exceeds the right by more than $.010$ and $.070$ respectively. The right side is convex. This excludes $c>0$ and finishes the proof of $p=c=0$.

## 4. Equality and scope

Trace adds across the cut. The first square has trace at most $k$, with equality only for complete units. Indeed pairwise row overlaps are at most one, so equality in the bound by the integral of unsquared overlaps forces all overlaps to be zero or one. Identical neighborhoods then form complete units. The second square has trace at most $1+G(x)$. Both bounds are attained simultaneously by taking complete units and an optimal second square. Its side is below two, so it is connected. Complementation there preserves the ordering of traces, proving the equality statement in both directions and the recurrence
$$
 \mathcal M(qd+r,d)=qd^4-r^4+\mathcal M(d+r,r).
$$
For positive remainder the number outside complete components on either shore is $b_{\rm out}=d+r<2d$. Applying the recurrence a second time requires a result at the new ratio. This proof leaves unrestricted disconnection and the sharp connected loss open.

Run `make quotient-two hole-slope` with the replay dependencies. The [arithmetic](../intervals/quotient-two/charges.py) checks the endpoint margins and 11,970 pairs of sorted shores. The [comparison guide](../intervals/quotient-two/) includes the integer witnesses and describes both exact checks. The graph arguments, including the earlier grouping and supplier estimates, require external review. The Lean theorem in this repository concerns degree six.

# A small cut forces a smaller counterexample

[Supplier loss](supplier-loss.md) · [Line charges and regrouping](concentration.md) · [Direct controls](../checks/cut_descent.py)

**Theorem for review.** Let $n=qd+r$, $q\ge2$, $1/3\le x=r/d\le3/5$. Take a four-cycle maximizer of degree $d$ on $n$ vertices per shore. Suppose it has fewer than $q-1$ complete components. Among all matched cuts with $(q-1)d$ rows and columns on one side and $d+r$ on the other, let $c_0 d^2$ be the fewest crossing edges in **one** direction. Regularity gives the same count in the other.

If $c_0\le1/1000$, then $c_0d>.603$ and there is an integer $j$ with
$$
 r-5c_0d\le j<r,\qquad
 \boxed{\mathcal M(d+j,j)-j^4-\mathcal M(d,j)>.425\,c_0^2d^4.} \tag{1}
$$
Here $\mathcal M$ is the maximum ordinary fourth trace. The left side is the advantage over the best graph with a complete component. Thus **no** optimizer at this smaller degree has even one complete component.

There are two different least-degree consequences.

* In a least-degree counterexample to full disconnection, $c_0>1/1000$ throughout $[1/3,3/5]$. The smaller side $d+j$ exceeds $2j$.
* In a least-degree counterexample to $b<3d$, where $b$ counts the side outside complete components, $c_0>1/1000$ throughout $[1/3,1/2]$. Here $j<r\le d/2$ implies $d+j>3j$. When $x>1/2$, (1) can instead lead to a smaller problem of quotient two. Minimality for the weaker assertion alone does not exclude that case.

Each least degree is taken among counterexamples at **all** ratios to its respective assertion. In either conclusion, after any $q-1$ deletions of whole $d$-squares with their lines, the remaining deficiency exceeds $d^2/1000$ edges. Indeed the union of the deleted sets defines one of the cuts. This strengthens the linear scale in the [preceding necessary condition](indirect-repair.md) under the stated hypotheses. It gives no contradiction for cuts above the threshold.

## 1. The suppliers at the minimizing cut

Use normalized units and the notation of [the concentration proof](concentration.md). In particular $k=q-1$, $F,H$ are the largest shortages on the two shores, and $F_*,H_*$ are the largest contributions from single labels of the earlier square $P$ after grouping. If $c_0=0$, the integer side achieves its trace cap by additivity and optimality, contrary to hypothesis. Thus $0<c_0\le.001$ and $d\ge3$.

At any cut attaining $c=c_0$ we claim
$$
 (1-x)(F+H)+F_*+H_*>2.01,\qquad F+H>1.206. \tag{2}
$$
Here the grouping can be taken as in Section 1 of that proof. The initial bound $C=k-T(P)<5.5c$ from its Section 3 gives $s=c+I\le C$ with $I$ the internal crossing mass. This initial estimate uses only $c\le.001$. The extra cutoff involving $1-x-x^2$ in the earlier theorem is unnecessary here.

Suppose the first inequality in (2) fails. Use the second charges of [Section 2](concentration.md#2-charging-the-lines) with $\gamma=1.005$, $\rho=.82$ and $\xi=(\gamma-\rho)/2$. Then $u+u'\le\gamma$ since when a floor is active $\xi+5/6<\gamma$. We first improve the bound on $s$.

At an $X$ edge bound both $A_0(\alpha)$ and the second charge $w$ by $\max(\max\alpha/2,u')$, and likewise use $\max(\max\beta/2,u)$ for $Y$. These two caps sum to at most $\gamma$. For the mixed choices this follows from $\max\alpha+F,\max\beta+H\le1$ by swaps, with $u\le\max(\xi,\omega F)$ and $u'\le\max(\xi,\omega H)$. Raise the caps to sum $\gamma$ within $[1/6,5/6]$. For $y,z\in[0,M]$ use $y+z\le M+yz/M$ at each cap. Since $A_0(\alpha)\le\alpha/2$, $w\le\omega g$, $\int_X\alpha g\le c^2$ and $\omega\le5/6$, the two product terms cost at most $(5/12)(6+6/5)c^2=3c^2$. Here and below the reciprocal sum is largest at an endpoint of the allowed segment.

Apply (2) of the concentration proof with the [supplier correction](supplier-loss.md#2-a-lower-bound-from-the-distribution-among-earlier-blocks) $2cI$ inside the brackets. Since $L=1-x-x^2\ge.04$,
$$
 C\le4(\gamma-L+5.5c+2I)c<4c.
$$
We used $I\le5.5c$ in this last step. Now (4) and (5) of the same proof with $p=0$ give
$$
 .035c+.18I\le
 [2.17(.82)+(1.04(.82)+5/6)7.43+.82(60/7)+1.10+.5+2.5+2]s^2<30s^2.
$$
The reciprocal estimates in Section 3 there use only $\gamma\ge1$ and $u,u'\le5/6$. Dividing by $c$ and putting $a=I/c\in[0,3]$ would give $.035+.18a<.03(1+a)^2$. The difference in the opposite direction is concave and positive at both endpoints. This proves the first claim in (2). As $F_*+H_*\le F+H$ and $2-x\le5/3$, it gives the second claim. Each shortage is at most $cd$ by its line mass, proving $c_0d>.603$.

## 2. Change the side and measure the price

Minimize $c+.2p$ over matched cuts with first side $k+p$ and $0\le p\le x$ on the grid. Then $p\le5c_0\le.005$ and $v=x-p>.328$. Moving a row and column into the first side increases $c$ by at most $(1-F-H)/d$ using lines realizing the two maxima. Hence $F+H\le1.2$, so (2) rules out $p=0$. Conversely shrinking by a pair gives $\max\alpha+\max\beta\le.8$. The possible common edge only improves each move. Swaps still give $\max\alpha+F,\max\beta+H\le1$.

Write $1+G(y)=\mathcal M(d+yd,d)/d^4$ for the degree-one optimum on side $1+y$. We claim
$$
 G(v)-G(x)+p^3\ge .02c. \tag{3}
$$
Suppose the contrary. With the first charges, cap $A_1(\alpha)$ and $\omega g$ at $\max(\max\alpha,\omega H)$ and use $\max(\max\beta,\omega F)$ on the other shore. Each is at most $.836$ and the sum is at most $\gamma$ since $1.2(.836)<\gamma$ and the mixed choices obey the swap bounds. Raise the caps to sum $\gamma$ in $[.169,.836]$. The two product terms cost at most $.836(1/.169+1/.836)c^2<6c^2$ since $A_1(\alpha)\le\alpha$ and similarly for $\beta$.

Using also $A_0\le A_1$, the preliminary bound (2) of the concentration proof gives
$$
 C\le p+G(v)-G(x)+4(\gamma-L+8.5c)c\le p+4c\le.005,
$$
where now $L=1-v-v^2\ge.04$. Group as before. The internal brackets in (4) of that proof are at most $.9$ by preference and the shrinking bound, and at most the respective total outside degrees $d_i,d'_j$. Hence their two charges together cost at most $.9I+s^2/.9$, by the product inequality at $.9$ and $\int d_i=\int d'_j=s$. Inserting the assumed failure of (3) into (4) gives
$$
 .030c+.10I<
 \left[1.10(p+s)+I/2+s/.9\right]s+8.5c^2
 \le (31/1125)s<.028s
$$
for $s>0$, impossible. At $s=0$ the strict inequality already fails. This proves (3) without assuming any lower bound on growth.

## 3. A fixed-side comparison

Put $j=vd$ and $M_v=\mathcal M(d,j)/d^4$. By complementing on side $1+v$, we have $G(v)=\mathcal M(d+j,j)/d^4-v^4$. Thus $G(v)\ge M_v$, with equality exactly when a degree-$j$ optimizer there can have a complete component.

Take a matrix $U$ attaining $M_v$ on the unit side. In its regular complement take $pd$ disjoint perfect matchings with union $V$. They exist by the bipartite matching theorem applied successively. Then
$$
 G(x)\ge T(U+V)\ge M_v+4v^2p^2+p^4.
$$
The first inequality uses a complete $x$-block beside $U+V$ at degree $x$. In the second, retain $T(U)$, $T(V)\ge p^4$ and the four terms with two adjacent $V$ positions. These terms are $2\|UV^\top\|_F^2+2\|U^\top V\|_F^2$. Both products have average $vp$ on the unit square, so each norm squared is at least $v^2p^2$. All discarded terms are nonnegative.

Combining with (3) yields
$$
 G(v)-M_v\ge(4v^2-p+p^2)p^2+.02c>.425p^2+.02c.
$$
Shrinking the moved cut by $p$ on each shore gives $c_0\le c+p$ since the newly exposed columns absorb at most $p$. As $.425(2p+c)<.02$, the last bound is at least $.425c_0^2$. Multiplication by $d^4$ proves (1).

For example, if $11/19+1/400\le x\le7/12$ then $c_0>1/2000$ for **any** counterexample at that ratio. Otherwise $v\in[11/19,7/12]$ and the smaller problem has quotient two with remainder ratio $1/v-1\in[5/7,8/11]$. The [paired theorem](paired-transfer.md) excludes (1). This is an exclusion of small cuts only.

Run `make supplier-loss`. The [new program](../checks/cut_descent.py) checks the rational constants and the adjacent-term inequality on all 98,732 ordered pairs of disjoint positive-degree regular matrices of the same side from two through five. These controls supplement the analytic argument. To rule out a least-degree counterexample on the ranges above it would now suffice to **produce** a cut with crossing mass at most $.001$. The [proof around one half](half-cut.md) works with a different cutoff and already gives the full conclusion there.

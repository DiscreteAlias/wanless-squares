# Two below a multiple of the degree

[Previous shortfall bound](near-multiples.md) · [Row counts](uniform-components.md) · [Checks](../checks/two_below.py)

**Reduction for review.** Fix $d\ge3$ and $n=(q+1)d-2$ with $q\ge1$. In any maximizer of four-cycles among simple $d$-regular bipartite graphs on $n$ vertices per shore, let $b$ count the vertices on one shore outside copies of $K_{d,d}$. Then

$$\boxed{b\le6d-2.}$$

The previous bound was $7d-2$. This reduces the proof to quotients two through five. The [full argument](shortfall-two.md) settles those quotients and classifies the optimizers. The argument uses two deletions. Applying the previous proof with three deletions would allow up to 34 holes at the third step for $d=32$ and quotient six, whereas the pooling argument against a one-hole block needs at most 30.

## 1. A one-hole block cannot occur

The following applies to **every** remainder. Strip all complete components. The residual graph is optimal at its own order by additivity. If its side is at least $2d$, no $d$ by $d$ block can have exactly one missing entry.

Indeed write the hole as $ij$ and the only boundary edges as $iz,wj$. Neither boundary edge is in a square. Such a square would need both edges and $ij$. Delete them and fill $ij$, gaining $(d-1)^2$ squares. If $wz$ is absent, insert it and finish.

Otherwise choose an exterior row $x$ missing $z$. There are at least $d$ exterior rows, and $z$ has just $d-1$ exterior neighbors. Since $x\ne w$, it has $d$ exterior neighbors. Some such neighbor $y$ is missed by $w$. Delete $xy$ and add $xz,wy$. This restores every degree. The loss from $xy$ is strictly below $(d-1)^2$, since equality would force a complete block on the original neighborhoods of $x,y$. Both cases strictly improve the graph, a contradiction.

## 2. Initial estimates

Suppose $b\ge7d-2$. The [quadratic bound](uniform-components.md) excludes $d\le6$. Write $u=2/d$, $v=1-u$, $b/d=Q+v$, so $Q\ge6$. Give vertices mass $1/d$ and write $T$ for the fourth trace divided by $d^4$. As in [the shortfall proof, Section 1](near-multiples.md#1-trace-budget-and-the-first-blocks), the construction gives

$$T\ge Q+v^4,\qquad b/d-T\le D:=v-v^4.$$

For $7\le d\le9$, take all blocks with at most $(d-1)/2$ holes. They are disjoint. The [row estimates in Sections 2–3](uniform-components.md#2-counting-holes-from-edges) give an aggregate contribution of at least $cd^2$ per exterior row to the ordinary deficit $bd^3-d^4T$, where $c=(1+1/d)/2$. For a block with $e$ holes put $y=e/d$. Its rows contribute at least $4y[1-1/d-(1+1/d)y]d^3$. Section 1 gives $2/d\le y\le(1-1/d)/2$. The concave quadratic coefficient exceeds $c$ at both endpoints for these three degrees. Thus $D\ge c(7-u)/d$, impossible since the right side exceeds $D$ by $226/2401,21/512,43/6561$, respectively.

## 3. Using two deletions

Take $d\ge10$, so $0<u\le1/5$. Apply [Sections 1 and 3 of the shortfall proof](near-multiples.md#3-smaller-shortfalls-and-crossing-edges) with $w=1/2$. Set

$$Z=D/(2-u),\qquad \gamma=(2+4Z)Z,\qquad \rho=\gamma/u.$$

There $\gamma\le.6336<v^2$ and $\rho\le3+5u-20u^2\le53/16$. For each of $Q$ successive heaviest whole unit deletions let $h$ be the signed increase in missing degree and $E$ the normalized trace removed beyond one. The signed removal lemma and final side estimate give

$$\gamma h-E\ge0,\qquad \sum(\gamma h-E)\le\gamma vu.$$

Before each of the first two deletions the side $N$ satisfies $N\ge6-u$. For its block with $e$ holes, $e/d^2\le D/N$. Therefore

$$y=e/d\le\frac{2(3-6u+4u^2-u^3)}{6-u}<1-1.5u,$$

since $2-6.5u+2u^2>0$. By integrality $e\le d-4$. Neither block was complete or had one hole in the original regular residual graph, and deletion leaves the remaining entries unchanged. Thus $u\le y\le L=1-2u$.

Put $A=y+u/2$, $t=yu/2$ and $x=A+t$. The crossing estimate of [Section 3](near-multiples.md#3-smaller-shortfalls-and-crossing-edges) applies with $x\le1$. It gives

$$\gamma h-E\ge t\min(\ell_0,\ell_1,\max(\ell_2,\ell_3)),$$

where

$$\ell_0=4-2x-\gamma,\quad \ell_1=4-4x,\quad
\ell_2=4-6x+\gamma,\quad \ell_3=2-2A-6t+\gamma.$$

We show $y\ell_i>\gamma v$ for $i=0,1$ on $[u,L]$, for $i=2$ on $[u,2u]$, and for $i=3$ on $[2u,L]$. Each product is concave in $y$.

* At $y=u$ the comparisons for $\ell_0,\ell_2$ reduce to $4-3u-u^2>\rho$ and $4-9u-3u^2>\rho(1-2u)$. Their mean treats $\ell_1$.
* At $y=2u$, $\ell_2\ge\ell_3$ since $A\le1/2$. The comparison for $\ell_3$ reduces to $4-10u-12u^2>\rho(1-3u)$.
* At $y=L$, $L\ell_0\ge.6(2-.634)>.634$, $L\ell_1/u=4L(1+u)>\rho v$, and $L\ell_3-\gamma v=u^2(6L-\rho)>0$.

For each comparison with $\rho$ on the right, substitute $53/16$ and check both endpoints of $[0,1/5]$ in the remaining concave difference. Hence each deletion contributes more than $\gamma vu/2$. This contradicts the total bound and proves $Q\le5$.

## 4. Reproduction

Run `make two-below`. The checks include the exact rational endpoints and direct tests of both exterior repairs. Section 3 uses continuous inequalities, without any assumption about a finite sampling grid. For smaller quotients the [last deletion](shortfall-two.md#4-the-last-deletion) uses the available exterior line degrees.

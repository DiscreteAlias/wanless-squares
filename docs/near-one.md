# A complete component uniformly near the next multiple

[Verification](verification.md) · [Arithmetic and graph controls](../checks/outer.py) · [Integer shortfalls](near-multiples.md)

**Theorem for review.** Let $n=qd+r$ with $q\ge2$ and

$$\frac{499}{500}\le r/d<1.$$

Every simple $d$-regular bipartite graph on $n$ vertices per shore maximizing four-cycles consists of $q-1$ copies of $K_{d,d}$ and the bipartite complement of a degree-$r$ maximizer on side $d+r$. Conversely, every such choice maximizes. With $\mathcal M$ the maximum ordinary fourth trace,

$$\mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r).$$

This covers all integer scales simultaneously. It does not require an upper bound on the quotient or any earlier interval certificates. The proof uses the rectangular counting inequality on [pp. 8–9 of the one-third paper](Wanless-Third.pdf#page=8), before its comparison with a construction. We give the needed specialization below.

The main issue is that a bound of order $(1-r/d)^3$ on the error in the trace cannot distinguish a single misplaced vertex at arbitrarily large scales. Instead we compare with a second graph and bound each error in terms of the actual mass outside two distinguished rectangles and the mass missing inside rectangles.

## 1. Finding the rectangles

Strip every complete component. The remainder is optimal by additivity. Put $u=1-r/d$, $v=1-u$ and let the remaining side in units of $d$ be $m-u$ for an integer $m$. Assume $m\ge3$. Every vertex has mass $1/d$. We sum with this mass at each index, including in matrix multiplication. Write $T$ for the resulting fourth trace, the integral of the product around an ordered four-step closed walk, allowing repetitions. On a regular matrix maximizing $T$ is equivalent to maximizing four-cycles since $d^4T=4C_4+nd(2d-1)$ at side $n$.

As a competitor take $m-2$ complete units. On the remaining side $1+v$ complement the union of a full square of side $v$ and a degree-$v$ matrix on side one, for instance $r$ cyclic diagonals. Its two singular directions of value $v$ include the constant direction, which changes to one under complementation. Therefore

$$T\ge m-1+v^4>m-4u,\qquad D=m-u-T<3u.$$

Let $p_{ij}$ be the mass of the intersection of row neighborhoods and $D_i=\int_j p_{ij}(1-p_{ij})$. The integral of $D_i$ equals $D$ by regularity. Also $p_{ij}(1-p_{ij})\le D_i+D_j$. Indeed $1-p$ is half the symmetric difference distance. Apply its triangle inequality through a third row, integrating over columns common to the first two rows and over third rows meeting that column. Extend the two integrals on the right to all columns of the respective row. This is the [overlap argument in Section 4.2](remainder-budgets.md#42-a-row-or-column-with-substantial-deficit).

Call rows with $D_i\le.10$ good. The other rows have mass $B\le10D<30u\le.30$. Intersections between good rows are below $.28$ or above $.72$. The latter relation is transitive by the triangle inequality, so it partitions the good rows. For a good row in a class of mass $R$,

$$|R-1|\le D_i/.72+\int_{j\ {\rm not\ good}}p_{ij}.$$

Indeed $\int_j p_{ij}=1$ and rounding good overlaps to zero or one costs at most $p_{ij}(1-p_{ij})/.72$ each. Thus $R>.56$ and $\sum R|R-1|\le D/.72+B$. Since $\sum R=m-u-B$, the number of classes differs from $m$ by at most $u+B+(D/.72+B)/.56<1$. There are exactly $m$.

For each column let $l_i$ be its neighbor mass in good class $i$, $L=\sum l_i\ge1-B$. Assign it to a largest class by $l_i$. In the identity $D=\int_{\rm columns}\int_{\rm neighbor\ pairs}(1-p_{ij})$ the pairs from different good classes cost at least $.72L(L-\max l_i)$ per column. Thus the mass $\tau_g$ of crossing edges at good rows is at most $D/[.72(1-B)]<.06$. Each assigned column group has mass at least $R-\tau_g>1/2$ by the edges from its good rows.

Assign each remaining row to a column group receiving its largest neighbor mass $l$. If good row $j$ sends mass $e_j$ outside its group, then $p_{ij}\le l+e_j$ for this remaining row $i$. Hence

$$D_i\ge(1-l)\int_{j\ {\rm good}}p_{ij}-\int_{j\ {\rm good}}e_j
\ge(1-l)(1-B)-\tau_g.$$

Integrating over these remaining rows bounds the total crossing mass by

$$\tau\le\tau_g+(D+B\tau_g)/(1-B)=(D+\tau_g)/(1-B)<.128.$$

Here we used $D\le.03$ and $\tau_g\le.03/(.72\cdot.70)$ in the last comparison.

## 2. Minimizing crossings

Minimize $\tau$ among partitions into $m$ matched row and column groups, each of mass at least $1/2$, using whole vertices. Let group $i$ consist of rows $R_i$ and columns $C_i$ with masses $r_i=1-a_i,c_i=1-b_i$. The offsets are signed and $\sum a_i=\sum b_i=u$. Write $H_i$ for the mass of holes in that rectangle, $H=\sum H_i$. Put $x_{ii}=0$ and let $x_{ij}$ for $i\ne j$ be the edge mass from row group $i$ to column group $j$. The outgoing and incoming totals satisfy

$$w_i=r_i b_i+H_i,\qquad z_i=c_i a_i+H_i,\qquad
w_i+z_i\le\tau,\qquad H=\tau-u+\sum a_i b_i.$$

Each positive offset is at most $\tau$. For $a_i>0,b_i\ge0$ use $w_i+z_i\ge a_i+b_i-2a_i b_i\ge a_i$ since $a_i\le1/2$. For $a_i>0,b_i<0$ use $z_i\ge a_i$. Transpose for $b_i$. Thus $r_i,c_i\ge.872$ and $d\ge100$ since $ud$ is a positive integer. Every line can move singly without violating the size constraints, and sends at least as much to its own group as to each other group.

Here is the coarse estimate we need from [the rectangular partition inequality](Wanless-Third.tex). In the notation of pp. 8–9 put $p_i=(r_i+c_i)/2-1$, $t_i=(w_i+z_i)/2$, and $U=\sum(p_i)_+$. Those pages bound the trace by

$$T\le m-2\tau+6.1\tau^2+U^3+2\tau U.$$

Specifically use the first display on p. 9 with $m$ groups. The estimates of the quadratic and imbalance terms use $\tau\le.14$ and the single moves only. Terms left from negative $p_i$ are nonpositive. For positive $p_i$, drop the negative terms, sum their cubes and use $4t_i\le2\tau$. This step works also for $U=0$. Here $\sum p_i=-u$ and $p_i+p_i^2+t_i\ge0$ by the hole count. Since $p_i\ge-.128$ and $t_i\le.064$ imply $p_i>-.08$, its negative part is at most $1.1t_i$. Hence $U\le1.1\tau$. We use no subsequent positive-remainder comparison from that paper.

It follows that $2\tau\le4u+8.5\tau^2$. Starting at $\tau\le.128$, substitute the current bound in $4u/(2-8.5\tau)$ to get the successive upper bounds $4.40u,2.47u,2.24u,2.22u$.

Put $\alpha=\tau/(1-\tau)$. Each sum of positive offsets on a shore is at most $\alpha$, by summing $z_i$ or $w_i$ over the corresponding groups. Each sum of negative parts is at most $\alpha$ as well. Moreover $a_i^++b_i^+\le\alpha$ by $w_i+z_i\le\tau$ with $a^+=\max(a,0)$. Thus

$$|a_i|,|b_i|\le\alpha\le2.28u,\qquad H\le\tau-u+2\alpha^2\le1.33u.$$

## 3. Keeping the cubic terms

Let $X$ be the crossing matrix, and let $J_3,J_4$ be the contributions from exactly three and four crossing steps, respectively. Write $t_i'=a_i+b_i$, $f(a,b)=-6ab(a+b)+3a^2b^2$, and put

$$P=m-4u+3\sum_i(t_i')^2+\sum_i f(a_i,b_i)-4\sum_{ij}a_j b_i x_{ij}.$$

We will use

$$T\le P+J_3+J_4-\ell H,\qquad \ell=2-26\alpha-8\alpha^2-(9+8\alpha)H. \tag{1}$$

Here and below all four positions are counted in trace units. Within one group suppress $i$. Let $h,k$ be the row and column hole degrees, $p=b+h$ and $q=a+k$ the respective crossing degrees. Write $p_j$ for a row's crossing degree to column group $j$ and $q_j$ for the transpose. The internal trace is at most

$$r^2c^2-4rcH_i+2r\int h^2+2c\int k^2+2H_i^2-3\int_{\rm holes}hk.$$

Expand the complete rectangle minus the holes and bound the trace of the holes by $\int_{\rm holes}hk$ by dropping a closing edge. One crossing step is impossible. The two adjacent crossing steps contribute at most

$$2\sum_i\left(\int_{R_i}\sum_{j\ne i} r_j p_j^2
+\int_{C_i}\sum_{j\ne i} c_j q_j^2\right),$$

by allowing every common internal neighbor in the other group. Opposite crossing steps contribute at most $2\sum_{ij}x_{ij}x_{ji}\le2\sum_i w_i z_i$.

For a row, let $l=\min(p,1-p)$. Single moves give $p_j\le l$. Splitting $p=b+h$ when $b\ge0$ gives

$$\sum_j r_j p_j^2\le b\sum_j r_j p_j+(1+\alpha)h l+(1+\alpha)b^- p,$$

where $b^-=\max(-b,0)$. Indeed multiply each square by $b/p+h/p$ and use $p_j\le p$ in the first part and $p_j\le l$ in the second. At $p=0$ this is immediate. If $b<0$ the last term covers the negative term and $h\ge p$. The integral of $b^-p$ here is at most $\alpha H_i$ since then $w_i\le H_i$. Transpose for the column bound.

For the terms charged at the holes, $h+l\le\min(2h+\alpha,1+\alpha)$, and similarly at the other end. The sum of the two upper bounds is at most $1+2\alpha+4hk$ by $x+y\le1+xy$ on $[0,1]^2$ applied after subtracting $\alpha$. Also $\int_{\rm holes}hk\le H_i^2$ by extension to all pairs. Thus the row and column square terms together, before the factor two, cost at most

$$\sum_{ij}(b_i r_j+a_j c_i)x_{ij}+
(1+\alpha)[(1+4\alpha)H+4\sum H_i^2].$$

In the first term expand $\sum b_i w_i+a_i z_i$ using Section 2. Use $w_i z_i=r_i c_i a_i b_i+(r_i b_i+c_i a_i)H_i+H_i^2$. The polynomial part is precisely $P$ because

$$r^2c^2+2rb^2+2ca^2+2rcab=1-2(a+b)+3(a+b)^2+f(a,b).$$

The coefficient of $H$, including the squared terms, is at most

$$-4(1-\alpha)^2+2(1+\alpha)(1+4\alpha)+4\alpha+4(1+\alpha)\alpha+(9+8\alpha)H.$$

In the last term we combined $8(1+\alpha)\int_{\rm holes}hk$ with the negative internal term before using $\int_{\rm holes}hk\le H_i^2$. Expanding gives exactly $-\ell$, proving (1).

### Improving the size bounds

Let $N=\sum(a_i^-+b_i^-)$ and $s_i=a_i^++b_i^+$. At an oversized group $H_i\ge c_i a_i^-$ and $H_i\ge r_i b_i^-$. Thus $N\le2H/(1-\alpha)\le2.1H$ and

$$\tau\le u+H+\alpha N\le u+1.05H.$$

Initially $\ell\ge1.25$. We have $\sum(t_i')^2\le6\alpha^2$ by $\sum s_i\le2\alpha$, $\max s_i\le\alpha$ and $N\le2\alpha$. Also $\sum |a_i b_i|\le2\alpha^2$. Three and four crossing steps cost at most $5\tau^2$ together by choosing two opposite crossing edges and dropping all remaining tests. Comparing (1) with $T\ge m-4u+5.96u^2$ gives

$$1.25H+5.96u^2\le(18+24\alpha+6\alpha^2+4\alpha+5)\alpha^2\le24\alpha^2.$$

Writing $a=\alpha/u$, we have $a/1.023\le\tau/u\le1+.0084(24a^2-5.96)$. This fails on $[1.4,2.28]$ by checking both endpoints of the convex difference of right and left. Thus $\alpha\le1.4u$ and $H\le.33u$.

Refine the comparison using $\sum(t_i')^2\le\alpha(2u+N)+N^2$ and $J_3+J_4\le5\int_X pq\le5(\alpha^3+2\alpha H+H^2)$. Indeed a path of three crossings is bounded by fixing its middle edge, and four crossings by dropping the closing edge. Expand $p\le\alpha+h,q\le\alpha+k$, using the degree cap one at the linear terms and extending the product to all pairs. For upper bounds $\alpha\le a u,H\le b u$ we have

$$\ell H/u^2\le3[a(2+2.1b)+(2.1b)^2]+.33a^3+.0006a^4+10ab+5b^2-5.96.$$

At $(a,b)=(1.4,.33)$, $\ell>1.60$ and the right side is below $12.87$. Hence $H\le.09u$ and $\alpha\le1.12u$ by $\tau\le u+1.05H$. At $(1.12,.09)$, $\ell>1.69$ and the right side is below $3.02$. This gives

$$H\le.03u,\qquad u\le\alpha\le1.05u,\qquad \ell\ge1.70. \tag{2}$$

The lower bound on $\alpha$ comes from the positive offsets on either shore.

## 4. The two distinguished groups

Choose $A,B$ with the two largest values of $s_i=a_i^++b_i^+$. Call all other groups the tail. Put $\delta=\sum_{\rm tail}s_i$, $N=\sum (a_i^-+b_i^-)$. A negative offset forces holes, for instance $H_i\ge c_i a_i^-$. Hence

$$N\le2H/(1-\alpha)\le2.1H,\qquad M=\sum s_i=2u+N\le2.1u.$$

The crossing mass involving the tail is at most $W=1.02\delta+2H$ by summing $w_i+z_i$ there. Let $J=\max(|a_A-b_B|,|b_A-a_B|)$. We have

$$|z_A-w_B|\le1.02\delta+H,$$

since on cancelling $x_{BA}$ the two remaining sums are each at most this much, using the total outgoing or incoming tail mass. Similarly bound $|w_A-z_B|$. Since $|a_A b_A-a_B b_B|\le2\alpha J$, Section 2 gives

$$J\le1.02\delta+2H+2\alpha J,\qquad J\le1.1\delta+2.1H.$$

For either of $A,B$, use $w_i+z_i\le\tau$ to get

$$s_i\le u+2\alpha J+H+N+\sum_{\rm tail}|a_j b_j|
\le u+4\alpha\delta+4H.$$

Here the last sum is at most $\alpha(\delta+N)$. Order the two labels for a moment so $s_A\ge s_B$. Then $s_A+s_B=M-\delta$, and

$$
\begin{aligned}
\sum(t_i')^2&\le s_A^2+s_B(M-s_A)+N^2\\
 &=M(M-\delta)/2+(s_A-s_B)(s_A-M/2)+N^2\\
 &\le 2u^2-u\delta+2uN+1.5N^2+\alpha(4\alpha\delta+4H).
\end{aligned}
$$

By (2) the last line is at most $2u^2-.95u\delta+9uH$.

Now order the same two labels so that $|a_A-b_B|$ is the smaller of the two discrepancies defining $J$. In the two cancellations used to bound $J$, the four tail sums together are at most $W$. Thus the sum of the two discrepancies is at most $W+2H$ plus $2\alpha$ times that sum, giving $|a_A-b_B|\le.53\delta+2.1H$.

Choose new offsets on the same integer grid. Let $a_A^*$ be $a_A$ clipped to $[0,u]$, $b_A^*=u-a_A^*$, $a_B^*=b_A^*,b_B^*=a_A^*$ and put all tail offsets equal to zero. Denote by $K$ the sum of the absolute changes over all offsets. The clipping moves $a_A$ by at most $H/(1-\alpha)$ using the total negative part on its shore. The movement of $b_B$ is at most $|a_A-b_B|$ more. The other two changes are bounded by these respective movements plus the absolute tail offsets on their shores, since totals are preserved. Thus

$$K\le2|a_A-b_B|+4H/(1-\alpha)+2(\delta+N)\le3.5\delta+14H.$$

Our competitor fills the new diagonal rectangles. It has only two crossing matrices, $AB,BA$. The first is square of side $1-a_A^*$ and has degree $b_A^*$, the second has side $1-b_A^*$ and degree $a_A^*$. This restores regularity on both shores. We specify the internal edges of these crossing matrices in Section 5. Quantities for the new graph carry a star. In this configuration (1) is exact with $H^*=J_3^*=0$. Indeed the common internal neighbors in each adjacent count fill their whole group, each line crosses into at most one group, and the opposite count equals $2\sum w_i^* z_i^*$.

The crossing masses satisfy

$$\sum_{ij}|x_{ij}-x_{ij}^*|\le2W+1.02K+H\le6\delta+20H.$$

To see this, discard tail cells and compare the other two by their row group totals, losing at most another $W$. Use $w_i=r_i b_i+H_i$ for the difference of totals. Each partial derivative of $f$ is bounded by $19\alpha^2$ on the offset box. Moreover

$$\left|\sum a_j b_i x_{ij}-\sum a_j^* b_i^* x_{ij}^*\right|
\le\alpha^2\bigg(\sum|x_{ij}-x_{ij}^*|+K\bigg),$$

since each new nonzero cell has mass at most $u$ and each of its two relevant offsets enters just once. As $\sum(a_i^*+b_i^*)^2=2u^2$, we obtain

$$P-P^*\le-2.85u\delta+27uH+\alpha^2(105\delta+402H). \tag{3}$$

## 5. Repairing the two crossing matrices

First resize the old $AB,BA$ matrices to the new dimensions by deleting surplus lines and adding empty ones. Identification of the retained vertices is arbitrary. The total mass of added and deleted lines is at most $K$, so at most $K$ edge mass is lost here.

In each square delete edges at excessive lines until no excess remains. The total mass deleted in this trimming is at most $F=(1+\alpha)K+2H$. Indeed on retained lines the initial degrees are bounded by $b_i+h$ or $a_i+k$. The total change of targets costs at most $(1+\alpha)K$ on those lines and their hole degrees integrate to at most $2H$. Added empty lines have no excess. Each deletion decreases the total excess by at least one edge in ordinary counts.

The new target crossing mass is $u-\sum a_i^*b_i^*$, at most $\tau+\alpha K$ by the identity of Section 2. The retained mass is at least $\tau-W-K-F$. The total row deficiency is therefore at most $W+(1+\alpha)K+F$. Fill a missing edge between deficient endpoints when possible. Otherwise for a deficient row $i$ and column $j$, choose a row $k$ missing $j$. Such a row exists since the target is smaller than the side, and is at target since every deficient pair is adjacent. Row $k$ has a neighbor $l$ missed by $i$. Replace $kl$ by $il,kj$. Each step removes one unit of row deficiency in ordinary counts and preserves the degree caps. A target of zero needs no additions. Thus the total mass of original edges lost from these matrices satisfies

$$R\le W+(2+\alpha)K+2F\le16\delta+63H.$$

Here is the trace cost, allowing highly concentrated holes. For any set of old crossing edges of mass $Y$, integrating $pq$ there costs at most

$$C(Y)=\alpha^2Y+2\alpha H+H^2.$$

Expand $p\le\alpha+h,q\le\alpha+k$. In the two linear terms use the degree cap one, and in the product term extend the integral to all pairs.

A walk with four crossing steps that uses any tail vertex has some edge touching the tail. Fixing a position and integrating both adjacent crossing degrees gives at most $4C(W)$ after summing positions. Every other such walk is entirely in one of the two retained matrices. Old walks lost there must use a deleted edge, costing at most $4C(R)$. Thus $J_4-J_4^*\le4C(W)+4C(R)$.

For exactly three crossing steps choose the internal step in four ways. The other three form a path through three distinct group labels. If the middle edge touches the tail the cost per choice is at most $C(W)$. Otherwise at least one of its two adjacent crossing edges touches the tail. For example integrate $p_{\rm tail}q$ over the middle edge, with $p_{\rm tail}$ the row degree to the tail. Here

$$\int p_{\rm tail}q\le\alpha\int p_{\rm tail}p+\int p_{\rm tail}k
\le\alpha(\alpha W+H)+\alpha H+H^2.$$

In the first integral on the right we sum over rows of the two main groups. Use $p_{\rm tail}\le p\le\alpha+h$ in the second integral over edges. The transpose covers the other choice. Hence $J_3\le12C(W)$.

## 6. Strict comparison

By (1) and (3),

$$
\begin{aligned}
T-T^*&\le-2.85u\delta+(27u-1.70)H+\alpha^2(105\delta+402H)+16C(W)+4C(R)\\
&\le[-2.85u+186\alpha^2]\delta+[27u-1.70+686\alpha^2+40\alpha+20H]H.
\end{aligned}
$$

Both coefficients are strictly negative for $0<u\le1/100$, $\alpha\le1.05u$ and $H\le.03u$. Thus optimality forces $\delta=H=0$. There are then no negative offsets and every tail group is a full unit block. Since $m\ge3$ this contradicts the removal of all complete components.

A nonempty regular remainder has side at least one in normalized units. Therefore $m=2$. Complementation on the remaining side changes only the constant singular direction in absolute value, proving the trace formula and both directions of the equality statement. The residual component is connected since its side is below two. For $d\ge2$ an unrestricted maximizing graph at $q\ge2$ is therefore disconnected throughout the stated interval.

One further reduction is automatic. Write $s=d-r$. The complement on the residual side has degree $r$ and side $2r+s$, with $s/r\le1/99$. Apply the [one-third theorem](Wanless-Third.pdf#page=1) to it. This leaves only the degree-$s$ problem on side $d$, and
$$\mathcal M(n,d)=qd^4+r^4-s^4+\mathcal M(d,s).$$
The equality cases follow by reversing these two complementations and adjoining the complete blocks.

The proof uses inequalities on the full interval. The controls in `make outer` test the arithmetic, the four walk types and the repairs on finite instances. The next open step is to extend the comparison to larger values of $u$ or to use a different estimate when the error in Section 6 exceeds the gain.

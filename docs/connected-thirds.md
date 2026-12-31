# Complete components through two thirds

[Repair estimates](repair-thirds.md) · [Exact comparisons](../intervals/connected-thirds/) · [Cut arithmetic](../intervals/connected-thirds/cut.py) · [Earlier interval](five-eighths.md)

**Computer-assisted theorem for review.** Let $n=qd+r$ with integers $d>0$, $q\ge2$, $0<r/d\le2/3$. Every simple $d$-regular bipartite four-cycle maximizer on $n$ vertices per shore has exactly $q-1$ components $K_{d,d}$. The remaining component is the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice works. At $r=0$ all $q$ components are complete.

The [previous proof](five-eighths.md) covers $[0,5/8]$. We prove the assertion on the closed interval $[5/8,2/3]$. We work directly with any optimizer, allowing a connected graph and any number of components. The proof has no premise on the shape or number of components at this order.

At $x=2/3$ the earlier charge $1+1-x-x^2$ is $8/9$. A mixed charge at a single line can already reach $1-x(1-x)/2=8/9$. Reducing the crossing threshold alone leaves zero margin in that comparison. We retain a linear saving in the complement repair and use a separate estimate to keep the squared shortage term small.

## 1. A small cut with a charge for moving lines

Give each vertex mass $1/d$ and use integrated products. The degrees are one and $T$ is fourth trace divided by $d^4$. Let $1+G(x)$ be the best trace on side $1+x$, where $x=r/d$. Put
$$
 k=q-1,\qquad \ell=x^4+(1-x)^4+(2x-1)^4+2(2-3x)^4,\qquad D=x-\ell .
$$
Taking $k$ complete units and an optimal remainder gives $T\ge q+G(x)\ge q+\ell$ for an optimizer. Indeed the [successive subtractions](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) from $1,x$ give shorter lengths $x,1-x,2x-1,2-3x,2-3x$ as a prefix since $2x-1\ge2(2-3x)\ge0$. Stop at zero. The concave $D$ has derivative $1/256$ at $51/80$. Its tangent there gives
$$
 D\le2760769/6144000<.45.
$$

Delete $q-2$ successive heaviest whole units, possibly none. On side $N=2+x$ let $e$ be $N$ minus the remaining edge mass. Write $Z$ for the largest missing mass of a deleted unit (initially zero) and $K$ for the current three-walk kernel. The [prefix bounds](hole-slope.md#extension-through-one-eighth) give
$$
 Z\le1/8,\qquad e\le D,\qquad K\le1-Z,\qquad
 T\ge N-D-\tfrac74\min(Ze,e^2).
$$
The numerical hypotheses used there are $D/(3+x)<1/8$, $1+x>(11/4)D$ and $2D<1$. If the next heaviest unit misses mass at least $1/8$, padding the neighborhoods at any entry of $K$ to unit mass gives $K\le1-1/8$. The [comparison `top`](../intervals/connected-thirds/) then gives $T<N-D-7e/32$, impossible. Delete this unit too. The prefix bounds therefore hold on side $1+x$.

Use `broad` there with $z=Z$ and cost $7Ze/4$ to get $e<.08$. Using `middle` and `tail` with $z=0$ and cost $7e^2/4$ gives $e<.013$. Use the corresponding movement row in the table below with the same quadratic cost. If $e\ge\eta$, it forces
$$
 W=\int f^2+\int g^2>2.23e-\eta
$$
for the shortages $f,g$ on the two remaining shores. Otherwise the additional moment test would hold and the comparison would contradict the trace bound.

| Row | Range of $x$ | $\eta$ | Lower bound for the final integer-side margin |
|---|---|---:|---:|
| mv0 | $[5/8,.635]$ | .00465 | .015875 |
| mv1 | $[.635,.645]$ | .0044 | .008082 |
| mv2 | $[.645,.655]$ | .0036 | .002486 |
| mv3 | $[.655,.66]$ | .00255 | .009131 |
| mv4 | $[.66,2/3]$ | .0021 | .002112 |

Take whole-line cuts into squares of sides $k+p,1+v$, $p+v=x$, $p,v\ge0$. By regularity the crossing mass $c$ is the same in both directions. Then
$$
 \boxed{\min(c+.23p)<\eta.} \tag{1}
$$
If $e<\eta$ take the deleted union. Otherwise sort $f,g$ separately in decreasing order. For either sorted function $h$, $\int h^2\le\int_0^e h$ by integrating $(\mathbf1_{[0,e]}-h)(h-h(e))\ge0$ and using $\int h=e$. Move the common prefix where $f+g>1.23$ into the first square. It consists of whole lines and has mass $p\le 2e/1.23<x$. Counting the edges in one direction and dropping the saving on intersections gives
$$
 c+.23p\le e-\int(f+g-1.23)_+\le2.23e-W<\eta.
$$

## 2. From the minimizing cut to paired groups

At a minimizer of (1), $p<.021$ and $3/5<v\le 2/3$. The [growth theorem](upper-growth.md) gives $G(x)-G(v)>p^3$ for $p>0$, and the difference vanishes for $p=0$. Unless $c=p=0$, we have $d\ge3$ by integrality. Use the [cut notation](concentration.md#1-cut-notation-and-the-prior-trace) with first square $P$, crossings $X,Y$ and $C=k+p-T(P)$. Write $a,b$ for the largest row and column shortages $\alpha,\beta$ in $P$, and $F,H$ for the maxima of the new shortages $f,g$ in the second square. As in the [swap argument](three-fifths.md#2-charges-at-a-minimizing-cut),
$$
 a+F,\ b+H\le1,\qquad F+H\le1.23,\qquad a+b\le.77\quad(p>0).
$$
The first two swaps keep the sizes. The next bound comes from enlarging $P$ by a row and column, and the last from shrinking it. The common entry only reduces the cost of the move.

Use the [supplier inequality (1)](supplier-loss.md#1-an-exact-loss-inside-the-crossing-terms) with [the new repair (1)](repair-thirds.md). Dropping the nonpositive supplier terms gives
$$
 C\le p+G(v)-G(x)+4\left[-L(v)c+3.10c^2+
 \int_X A_0(\alpha)+\int_Y A_0(\beta)+\omega W\right],
$$
where
$$
 L(v)=1-v-v^2+.45(1-v)(2v-1),\quad\omega=.70,\qquad
 A_1(t)=t-v(t-v)_+/2,\quad A_0(t)=A_1(t)-t/2.
$$
In particular the terms $3.10c^2$ and $.70W$ come from $1+2.10$ and $.50+.20$. In [the line inequalities (2)–(5)](concentration.md#2-charging-the-lines) use the first choice of charges, with these replacements throughout. Thus the exterior charges on $X$ are $A_0(\alpha),\omega g$ preliminarily and $A_1(\alpha),\omega g$ in the final line estimate. Transpose for $Y$.

Take $\gamma=.902$. The preliminary caps, each bounding both charges in its orientation, are
$$
 \max(A_0(a),\omega H),\qquad \max(A_0(b),\omega F).
$$
For $p>0$ use $A_1$ instead for the final caps. In each case the caps sum to at most $\gamma$ and each is at most $.74$. Indeed $A_0(1)<.389$, $A_1(t)\le t$, $A_1(.77)<.736$, and $1.23\omega<\gamma$. The mixed choices use $A_1(t)+\omega(1-t)\le.70+.30v\le.90$, since the slope after $v$ is $.30-v/2\le0$.

Raise the caps to sum $\gamma$ within $[.16,.74]$. For $y,z\in[0,M]$ use $y+z\le M+yz/M$. Dropping the edge indicator, the product integral on each orientation is bounded by $\omega c^2/2$ preliminarily and $\omega c^2$ finally. The combined product coefficients are thus at most $5.33/2$ and $5.33$, using $.70(1/.16+1/.74)<5.33$. Consequently
$$
 C\le p+4(\gamma-L(v)+5.765c)c\le p+4c<\eta/.23<.021,
$$
since $L$ decreases to $-11/180$ and $\eta\le.00465$.

Apply [grouping and diagonal counting](concentration.md#grouping-the-earlier-lines) to get $k$ paired labels in $P$, with internal crossing mass $I$ and $s=c+I\le C$. Each line prefers its own label to each other label. For clarity, that application allows $p$ up to $.021$. In the selection induction $h+p\ge h$ with $h$ labels left, and the rounding and offset estimates use only $s,C\le.033$. In the diagonal estimate, for $p,s\le.033$ the cube cost satisfies
$$
 (p+1.04s)^3-p^3\le3(1.04)^3(.066)(p+s)s<.23(p+s)s
$$
when $s>0$, with equality zero throughout at $s=0$. The square absorption uses $1/(2-2.04(.033))<.54$. These bounds retain all constants of (3) there.

## 3. Positive movement

Let $y$ be the upper endpoint of the current band, $L=L(y)$ and $g_0=1+L-\gamma$. In particular $g_0>.0368$. If $p>0$ each internal bracket in the [line estimate (4)](concentration.md#2-charging-the-lines) is bounded by $(1+.77)/2=.885$ by preference, and by the line's total outgoing degree. Apply the product inequality on internal crossings at cap $.885$, with total error at most $s^2/.885$. With the final exterior caps and strict growth, (4) there requires
$$
 g_0 c+.115 I<
 [1.10(p+s)+.5I+s/.885]s+8.43c^2. \tag{2}
$$
For fixed $p,c$ the right minus the left is convex in $s=c+I\in[c,p+4c]$.

* At $s=c$ the right side is at most $10.67\eta c\le g_0c$, by (1) and the five rows of the table.
* At $s=p+4c$ use $c\le s/4$ and $p\le s$. The left side is at least $\min(.115,(3(.115)+g_0)/4)s\ge.095s$. The right side is at most $(2.70+1/.885+8.43/16)s^2\le4.36s^2\le.095s$ since $s<\eta/.23$.

This excludes (2), including at zero.

## 4. Integral first side

Now $p=0$. Put $\rho=.88,\ \xi=(\gamma-\rho)/2=.011$ and
$$
 u=\max(\xi,\omega F),\quad u'=\max(\xi,\omega H),\quad
 b_0=\gamma-u-u',\quad A_r=\gamma-u,\quad A_c=\gamma-u'.
$$
We have $0\le b_0\le\rho$ by $F+H\le1.23$ and the floors. To use [the integer-side inequality (5)](concentration.md#integer-first-side-p0), set
$$
 A_*(t)=A_1(t)+(t-.76)_+(1-t)/(2t)
$$
with correction zero at zero. On the support, $(t-.76)(1-t)\le vt(t-v)$ since $.60(.76)>.24$ and $v\le2/3$. Thus $A_*\le t$. It increases up to $A_*(1)=1-v(1-v)/2$ (derivative $(1-v)/2+.38/t^2$ above $.76$), so $A_*+\xi\le\gamma$. For the mixed bound below $.76$ use Section 2. Above $.76$ the largest $A_1(t)$ occurs at $v=2/3$, giving
$$
 \gamma-A_*(t)-\omega(1-t)\ge
 \frac{8t}{15}+\frac{.38}t-\left(.878+\frac1{45}\right)>0
$$
by the arithmetic-geometric mean inequality. These are the pointwise conditions needed in (5).

Suppose $c>0$ and put $j=I/c$. Use consecutive intervals $[h,H_0]$ for $b_0$ on the mesh
$$
 0,\ .18,\ .36,\ .54,\ .72,\ .88 .
$$
Define
$$
 m=\max(.20,h+\xi),\quad n_0=\gamma+h-m,\quad
 S=1/m+1/n_0,\quad P_0=1/(mn_0).
$$
Both $A_r,A_c$ are at least $m$, and their sum is $\gamma+b_0\ge\gamma+h$. Hence $S,P_0$ bound the sum and product of their reciprocals by taking the most unequal split of the minimum sum. Both preliminary caps are at most $M=\max(.389,\gamma-h)$ since $u+u'\le\gamma-h$. When $2M<\gamma$, use caps $M,M$ in the preliminary bound, with product coefficient $\omega/M<5.33/2$. Thus
$$
 0\le j\le J=4[\min(\gamma,2M)-L+5.765\eta]-1 .
$$
Use $J_r\le c/A_r+I/\rho$ and its transpose in (5) there. Combining with (4) and dividing by $c$ gives the necessary inequality
$$
\begin{aligned}
 g_0+.12j\le\eta\big[&
 (2.17H_0+1.10)(1+j)^2+.5j^2+3.10\\
 &+(1.04H_0(1+j)+.70)(S+2j/\rho)\\
 &+\rho(P_0+Sj/\rho+j^2/\rho^2)\big].
\end{aligned}
$$
At $0,J$, the left side exceeds the right side by more than $.0021$ for every pair of intervals. The least difference is $3327791/1575000000$. The table in Section 1 gives the minimum margin in each ratio band rounded down to six places. The [rational check](../intervals/connected-thirds/cut.py) evaluates all 50 endpoints. Convexity of the right side excludes every intermediate $j$. This forces $c=p=0$.

## 5. Equality and consequences

At the zero cut the trace is additive. On the first square it is at most $k$, by bounding each row overlap squared by the overlap itself. Equality requires every overlap to be zero or one, hence $k$ complete components. The second square has trace at most $1+G(x)$, and cannot split since its side is less than two. Both maxima can be attained together. Complementation on the second side gives all equality cases in both directions and the maximum ordinary trace
$$
 \mathcal M(qd+r,d)=qd^4-r^4+\mathcal M(d+r,r).
$$

On the new band $(d-r)/r\in[1/2,3/5]$. The [three-fifths theorem](three-fifths.md) applies at quotient two in the smaller problem, so we also have
$$
 \mathcal M(qd+r,d)=qd^4+r^4-(d-r)^4+\mathcal M(d,d-r).
$$
For $d=3m,r=2m$ this is $(81q+18)m^4$. The optimizer is unique up to relabeling. After the $q-1$ complete components, take the bipartite complement on side $5m$ of the disjoint union of $K_{2m,2m}$ and the bipartite complement on side $3m$ of three disjoint $K_{m,m}$. The last step is forced by divisibility. In general any further recursion needs its own ratio check.

Any connected optimizer on side at least $2d$ must now have side **strictly above $8d/3$**, since it is optimal at its own order. In the [possible mixed pair](mixed-pair.md), the large component has normalized side $k-p=(k-1)+(1-p)$ with $k-1\ge2$. Thus $1-p>2/3$ and $p<1/3$. More generally the union of the noncomplete components of any optimizer is itself optimal by replacement. If its side $b$ is at least $3d$, it must exceed $11d/3$. These are necessary conditions. The unrestricted bounds $b<3d$ and $b<2d$ and a general sharp loss under connectedness remain open.

Run `make connected-thirds`. The three comparison implementations share the witnesses. Separate internal reviews challenged the repair estimates, coefficient reconstruction and cut constants. The proof uses the cited earlier results and analytic inequalities in addition to exact finite computations. External mathematical review is pending. Only degree six has a Lean formalization here.

## 6. A direct test at the smallest endpoint

The [independent enumeration](../checks/thirds_endpoint.cpp) uses no bounds on the objective. At $d=3,q=2,r=2$ the side is eight. Fix the first row by column symmetry and sort the remaining seven masks with repetitions. Require every column needing all remaining rows and forbid saturated columns. Each valid representative has weight $56\cdot7!/\prod m_i!$ where the multiplicities refer to the last seven rows only. Sum the binomial coefficients of the row overlaps taken two at a time to count four-cycles. Start from the columns of the first row and repeatedly include every row meeting a reached column and all its neighbors to test connectedness.

The 127 disconnected and 96,240 connected representatives have maxima of 15 and 11 four-cycles respectively. Among labeled matrices, 1,881,600 attain 15 and 101,606,400 connected ones attain 11. The predicted construction accounts for all unrestricted winners, since choosing the complete three by three block, the two by two block of the complement and the remaining matching gives
$$
 \binom83^2\binom52^2 3! = 1{,}881{,}600.
$$
A second count of all labeled matrices keeps the number of columns needing each possible amount. For the next row choose three columns among the positive demands and decrement their demands. Weight each choice of counts by the product of its binomial coefficients. Both counts give 24,046,189,440. This test checks one instance of the all-order result.

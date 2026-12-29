# Uniform disconnection around three eighths

[Exact center and all its equality cases](three-eighths.md) · [Interval certificates](../intervals/around-three-eighths/) · [Sharp terminal inequality](thirds-terminal.md)

**Theorem for review.** Write $n=qd+r$ with $q\ge2$ and $0<r<d$. Suppose

$$\frac{7499}{20000}\le \frac rd\le\frac{7501}{20000}.$$

Among simple $d$-regular bipartite graphs on $n$ vertices per shore, every maximizer of the number of four-cycles has $q-1$ complete components of side $d$ and a connected residual component of side $d+r$. The latter is the bipartite complement of any degree-$r$ maximizer at that side. Conversely every such choice works. For the maximum fourth trace this gives

$$\mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r).$$

At $r/d=3/8$ the residual is [classified explicitly](three-eighths.md). Elsewhere in this interval the conclusion is recursive. This computer-assisted proof uses the analytic lemmas cited in the center proof and the two independent exact checks of each finite comparison. It requires mathematical review.

## 1. Keep the actual smaller optimum

Use [the center proof's conventions](three-eighths.md#1-normalization-and-the-child-problem), in particular vertex mass $1/d$ and normalized fourth trace $T$. Put $a=r/d$, $s=3/8$, $g=45/1024$ and $\epsilon=.00005$. For any grid value $v$, let $G(v)$ be the optimum at degree $v$ and side $1+v$ minus $v^4$. Complementation gives optimum $1+G(v)$ at degree one on that side. The proposed graph is attainable and scores $q+G(a)$.

We need only a lower bound for $G(a)$. Put $b=1-2a$ and $c=3a-1$. Then

$$G(a)\ge g_0(a)=2a^4+b^4+c^4+\min(c,b-c)^4.$$

Indeed the construction with side $x+y$ and degree $x$ has excess over $x^4$ symmetric in $x,y$ by complementation. If $x\ge y$, removing a complete $y$-block in the complement adds $y^4$ to the excess for the pair $(x-y,y)$. Starting at $(1,a)$, subtract $a$ twice, $b$ once, $c$ once and then the smaller of $c,b-c$ once. Discard the remaining nonnegative excess. This works on the original grid. At $s$, $g_0(s)=g$. Each piece of $g_0$ is convex, so its endpoint tangent gives

$$g_0(a)\ge g+\begin{cases}.34375(a-s)&a\le s,\\ .28125(a-s)&a\ge s.\end{cases} \tag{1}$$

**Finding a cut.** Let $\Delta=q+G(a)-T(A)\le10^{-9}$. Use the deletion argument of [three eighths, section 2](three-eighths.md#2-finding-a-cut-for-every-quotient). The same $C=.332$ works since $a-G(a)+10^{-9}<C$ by (1). After $q-2$ deletions the largest hole mass $Z$ is at most $C/(3+a)<.1$ and the deficit is at most $C$. The inherited kernel cap is $1-Z$. The loss beyond one per deletion totals at most $2Z(1+Z)e\le2.2Ze$.

The [first and second interval comparisons](../intervals/around-three-eighths/) therefore force $e<.03$. Use the sharper prefix cost $P(e)=2e^2+8e^3/3$ from the center proof. The chord of $P$ on any interval dominates $P$ there. Hence the low comparison forces a unit with fewer than $.03$ holes. After deleting a heaviest one the deficit is below $.06$. The near, middle and far comparisons now give $e<\eta=.00585$. In these applications the numerical upper bound uses $g_0(a)$, and the lower score bound uses $G(a)\ge g_0(a)$.

Write $m=q-1$. Minimize $e+.62p$ on whole matched cuts near the deleted union with masses $m+p,1+v$, where $v=a-p$ and $p,v\ge0$, [as at the center](three-eighths.md#3-moving-the-cut). No fraction with denominator below eight lies in the interval. Thus the same single moves are available, and

$$e+.62p<\eta,\qquad p<.0075,\qquad v>.36745.$$

## 2. A uniform comparison on the original grid

We prove

$$G(v)\le G(a)-.01p. \tag{2}$$

Assume otherwise, so $p>0$. Take an optimizer at $v$. Its score exceeds $v^4+g-.000093$ by (1). This is greater than $(7/8)(1+v)v^3$ throughout the stated range since the difference decreases with $v$ and is positive at $.37505$. If its heaviest $v$-square has holes $E=v^2u$, then $u<1/8$ by the neighborhood kernel bound. Delete that square with all its lines. As in [the fixed-side argument](three-eighths.md#1-normalization-and-the-child-problem), the remaining unit $D$ satisfies

$$T(D)\ge G(v)-2v^4u^2(1+u),\qquad |D|=v-v^2u.$$

**A single terminal side works on both sides of the center.** Put $b_*=\max(s,v)$. Divide vertex masses by $b_*$ and pad the resulting side $1/b_*$ to $8/3$ by isolated vertices. For $b_*=s$ no padding is needed. For $b_*=v>s$ first split every vertex into three identical copies, replicating all pairs of incident classes, then add $8vd-3d$ isolated vertices per shore of mass $1/(3vd)$ each. This preserves the rescaled trace, gives exactly the claimed side and leaves all degrees at most one. The deficit is

$$e'=\frac83-\frac1{b_*}+\frac{b_*-v}{b_*^2}+\left(\frac{v}{b_*}\right)^2u<.18,$$

since $b_*-v\le.0075+\epsilon$ when $a<s$. More precisely $b_*-v<.00755$, so the upper bound is at most $8/3-1/.37505+.00755/s^2+1/8<.18$.

Apply the [sharp comparison at side 8/3](thirds-terminal.md#terminal-inequality). Discard the nonnegative padding contribution to the deficit and use $v\le b_*$. This gives

$$G(v)\le \tfrac{20}{9}b_*^4-.295b_*^2(b_*-v)-b_*^2v^2u[.295-2u(1+u)].$$

The first two terms are bounded above by the piecewise line $\ell(v)$ through $(s,g)$ with slopes $.04$ on the left and $.47$ on the right. Indeed $.295s^2>.04$ and $(80/9)(.37505)^3<.47$. Both slopes are at least $.04$, so $\ell(v)\le\ell(a)-.04p$. By (1), $\ell(a)-G(a)\le.304\epsilon$. Failure of (2) would imply

$$ .03p+b_*^2v^2u[.295-2u(1+u)]<.304\epsilon.$$

On $[.004,1/8]$ the cubic in $u$ is concave. Even replacing $b_*^2v^2$ by $s^2(.36745)^2$, both endpoint values of the product exceed $.304\epsilon$. Thus $u<.004$.

**Integral enlargement.** Use the [smaller-ratio filling argument on p. 8 of Five Sevenths](Wanless-Five-Sevenths.pdf#page=8). We include the calculation since it compares on the original grid even when $p$ is just one vertex. Enlarge the chosen square on both shores by $p$ with all new pairs there present. This gains at least $a^4-v^4-4(2vp+p^2)E$ by counting spoiled rectangles. The outside unit $D$ has degrees $v-f_i,v-g_j$ with both shortages integrating to $E$ and each line needs an increment $p$ there. Write $K_0=DD^\top D$.

Put fractional weight $p/(1-v)$ on every zero of $D$. Trim rows and then columns to loads at most $p$, losing mass at most $pE/(1-v)$ in each pass. On these zeros maximize packing weight $K_0+a^2$ with those capacity constraints. Integral bipartite flow attains at least the trimmed weight. If $E=0$, equality of loads can be imposed by the untrimmed fractional packing. Otherwise any remaining pair of demands can be filled directly or with one deletion. Indeed each opposite set of nonneighbors has mass at least $1-a$. There must be an edge between them since $v(1-a)-E>a^2$, and degrees have only increased and are at most $a$. Delete such an edge and add the two missing edges.

Use the fixed tangent of $T/4$ just before filling, which on $D$ is at least $K_0$ and at most $a^2$. Each unit of packing avoids at most one deletion in this budget. Hence the gain in the tangent is at least the packing weight less $pa^2$. We have $\int K_0\ge v^3-3v^2E$ by summing products of endpoint degrees, $K_0\le v^2$ and $T(D)\le2v^4+(v-2v^2)^2$ by the squared singular value cap $v^2$ and total at most $v$. Thus the weight before trimming is at least

$$\frac{p}{1-v}\,[v^3-3v^2E-2v^4-(v-2v^2)^2+a^2(1-v+E)].$$

Subtract at most $2pE(v^2+a^2)/(1-v)$ for trimming. Including the initial spoiled rectangles, convexity yields

$$\frac{G(a)-G(v)}{4p}\ge
\frac{v^2(1-2v)(3v-1)-(5v^2+a^2)E}{1-v}-(2v+p)E>.0025.$$

Use $v>.36745$, $v\le a\le.37505$ and $E<.004(.37505)^2$. This contradicts the assumed failure of (2).

## 3. Assembly and equality

Apply [sections 4–6 of three eighths](three-eighths.md#4-repair-and-grouping), retaining the actual $G(a)$ in $\Delta$. The changed estimates are as follows.

* In the ordinary repair take $L=.48428\le1-a-a^2$. Still $1-v/2\le W=.817$ and $v(1-v)>.2$. The same initial pairing gives $C_B\le p+3.47e+\Delta<.0205$ by (2).
* Grouping and the diagonal estimate are unchanged. For the charge shift with $\rho=.78$, $\rho-\sqrt{.56}<.36745(.56-.37505)/2$, so $A_*(z)\le z$. The two offset arguments still give $\mathcal R\le1.325e+.78I+3.22eS+6.8S^2$.
* The gain coefficient of $p$ in the center equation (3) becomes $.0025-p^2/4>.002$ by (2). Charge $1.10pS$ to $e+I$ using $p<.0075$. The coefficients left over are at least $.15$ and $.211$ respectively.

With $I$ the internal crossing mass and $S=e+I$ this gives

$$\Delta/4\ge.002p+.15e+.211I-7.9S^2-3.22eS-.5I^2-2.5e^2
\ge .002p+.003S.$$

The last quadratic is the same one checked at the center. The [rational inequalities](../intervals/around-three-eighths/scalars.py) check the changes above. A maximizer must have $p=e=I=0$. Each of the $m$ labels has at least unit mass on both shores and the totals are $m$. Thus each gives a complete component. The residual has side $1+a<2$ and degree one, hence is connected. Equality forces its complement to achieve $G(a)$, and any such smaller optimizer gives equality.

For connected competitors the same contraction argument gives a loss of at least $\min\{2.5\cdot10^{-10}d^4,.0015(q-1)d^2\}$ four-cycles. The proof says nothing about ratios beyond the indicated endpoints. Widening the interval will require renewed control of the terminal comparisons and the same-grid growth estimate.

# A linear bound for each fixed shortfall

[Quadratic bound](uniform-components.md) · [One below a multiple](one-below.md) · [Signed removal lemma](quarter-removal.md) · [Arithmetic controls](../checks/one_below.py)

**Theorem for review.** Let $n=qd+r$, $0<r<d$, and put $s=d-r$. In any four-cycle maximizer among simple $d$-regular bipartite graphs on $n$ vertices per shore, let $b$ count the vertices per shore outside the complete components. Then

$$\boxed{b\le (4s-1)d-s.}$$

Thus only quotients up to $4s-2$ can remain, independently of $d$. For $s=1$ the [exact result](one-below.md) is $b=2d-1$. For $s=2$ this argument leaves quotients up to six. The [subsequent proof](shortfall-two.md) gives the exact value $b=2d-2$. For $s=3$ the [three-below theorem](shortfall-three.md) gives $b=2d-3$. For $s=4$ the [four-below theorem](shortfall-four.md) gives $b=2d-4$. For $s=5$ the [multi-deletion argument](multi-deletion.md) gives $b=2d-5$. For $s=6$ the [six-below argument](shortfall-six.md) gives $b=2d-6$. For $s=7$ the [seven-below argument](shortfall-seven.md) gives $b=2d-7$. For varying $s$ take the smaller of the bound here and $b<.97d^2$. Neither gives $b<3d$ uniformly.

## 1. Trace budget and the first blocks

The [one-below theorem](one-below.md) handles $s=1$. Take $s\ge2$ and put $u=s/d,\ v=1-u,\ w=1/s$. Remove all complete components. Write $b/d=Q+v$. The remaining graph is optimal at its own side by additivity and has no complete component. Suppose $Q\ge4s-1$, so $b/d\ge4s-u$. If $u>1/4$ then $4s\ge d+1$ by integrality, contradicting the [quadratic bound](uniform-components.md). Thus $u\le1/4$ and $d\ge8$.

Use the [normalization and notation for deletion](one-below.md#1-target-and-normalization). Each vertex has mass $1/d$. A binary matrix $M$ of side mass $N$ and line degrees at most one has missing degree $\epsilon=N-|M|$ and normalized fourth trace $T$. Initially

$$T\ge Q+v^4=N-D,\qquad D=v-v^4.$$

Indeed take $Q-1$ complete components. On side $1+v$ complement the union of a complete block of side $v$ and any $v$-regular matrix on side one (use $r$ cyclic diagonals). The two blocks each supply a singular value $v$. Complementation replaces the constant singular value by one and preserves the others.

Put $Z=D/(2-u)$ and $\gamma=(2+4Z)Z$. On $0<u\le1/4$ the numerator $D$ is increasing, since $4v^3-1>0$, and the denominator decreases. Hence $Z\le Z(1/4)=111/448<1/4$ and $\gamma+Z<1$.

Delete a heaviest whole $d$ by $d$ block with its lines at each of $Q$ steps. Let $t=e/d^2$ denote its missing mass, $h$ the signed change in $\epsilon$, and $E$ the trace removed minus one. At every step before deletion,

$$N-D-\gamma\epsilon\le T\le (1-t)(N-\epsilon),\qquad t\le D/N\le Z.$$

The lower bound holds initially. The upper bound follows by padding the neighborhoods at an edge to size $d$. Since $N\ge2-u$ and $1-\gamma>Z$, the two bounds force $\epsilon<N$ and $t(N-\epsilon)\le D-(1-\gamma)\epsilon\le(D/N)(N-\epsilon)$. The [removal lemma](quarter-removal.md) now gives $E\le\gamma h$, using its first slope for $h\ge0$ and its second for $h<0$. This propagates the lower bound.

Before each of the first $s+1$ deletions, $N\ge3s-u$. Thus the hole counts there satisfy

$$y=e/d\le\frac{3-6u+4u^2-u^3}{3-uw}\le1-u,$$

where the last bound follows by multiplying out with $w\le1/2$. All these blocks are disjoint, and their internal entries are unchanged from the regular optimizer after stripping complete components. None can be complete. If one has $e\le s-1$, its hole count plus that of any of the other $s$ blocks is at most $d-1$. By the [two-block pooling lemma](uniform-components.md#1-pooling-two-blocks) there must be at least two edges between it and each other block **in the regular optimizer**. This is impossible since its total boundary there is $2e$. Hence $y\ge u$ for each of these deletions. In particular the first block is heaviest in the regular optimizer, so **all** its $d$ by $d$ blocks have at least $s$ holes.

## 2. Larger shortfalls by row counts

Suppose $1/5<u\le1/4$. Use the disjoint blocks with at most $(d-1)/2$ holes and the row counts from [the quadratic bound, Sections 2 and 3](uniform-components.md#2-counting-holes-from-edges). The total ordinary deficit $bd^3-d^4T$ in the regular optimizer is at most $d^4D$. Each row outside those blocks contributes at least $d^2/2$ by the neighborhood hole count. On each such block the contribution of its rows, divided by $d^3$, is at least

$$4y[1-1/d-(1+1/d)y]\ge1/2.$$

Indeed $1/5\le y\le(1-1/d)/2$, and this concave quadratic takes endpoint values $.64-.96/d$ and $(1-1/d)^3$, sufficient for $d\ge8$. Therefore

$$D\ge b/(2d^2)\ge u(2-1/(2d)).$$

But $D/u=3-6u+4u^2-u^3$ decreases and is below $1.952$ here, impossible for $d\ge11$. For $8\le d\le10$ in this range, $u\ge2/9$ by integrality, giving $D/u<1.86<2-1/16$.

## 3. Smaller shortfalls and crossing edges

It remains to consider $0<u\le1/5$. Multiplication by $2-u$ gives

$$1.5u-2.25u^2\le Z\le1.5u-2u^2,\qquad 2.9\le\rho:=\gamma/u\le3.4.$$

For the lower price bound use $Z\ge u$ in the quadratic term of $\gamma$, giving $\rho\ge3-.5u$. For the upper bound use $\rho\le3+5u-24u^2+16u^3\le3+5u-20u^2$. Also $Z\le.22$, so $\gamma\le.6336<v^2$.

The final side is $v$, so $\epsilon_f\ge vu$ and $T_f\le v^2(v-\epsilon_f)$ by bounding both neighborhoods by the whole remaining side. Since $\sum h=\epsilon_f$, comparison with the initial construction yields

$$\sum_{\rm steps}(\gamma h-E)\le\gamma\epsilon_f+T_f-v^4\le\gamma vu. \tag{1}$$

For the first $s+1$ blocks, Section 1 now gives

$$u\le y\le L=1-1.6u,\qquad A=(e+1)/d=y+uw,\quad t=yuw,\quad x=A+t\le1.$$

Indeed $w\le1/2$ and $.7-3.2u+u^2>0$ give the new upper bound after clearing the denominator. Write the matrix at such a step in blocks $B,X,Y,R$ in reading order and put $H=J-B$. At a hole let $a,b'$ denote the row and column degrees of $H$. Counting the union of the two lines gives $a+b'\le A$. The [crossing expansion](one-below.md#2-the-first-deletion) gives

$$T(B)\le1-4t+2\int_H(a+b'-1.5ab')+2t^2.$$

At an edge of $X$ in that row let $\chi,g$ be the actual row and column degrees in $X$. We have $\chi\le a$ and $|X|\le t$, hence $\chi+g\le A$ by union counting in $X$. The four terms of $J_X=(MM^\top M)_X-XX^\top X/2$ give

$$J_X\le(1-a)g+\chi(1-g)+\chi g/2+t=t+j_X,\qquad
j_X=\chi+(1-a-\chi/2)g\le A.$$

The final term bounds the contribution through $Y$ by $|Y|\le t$. Use the transpose for $Y$. We claim that for any such pair of edges in the row and column of a hole,

$$a+b'-1.5ab'+j_X+j_Y\le1+A. \tag{2}$$

Assume $a\ge b'$ by transposition. For $a\le2/3$ substitute $g\le A-\chi$ with nonnegative coefficient. The resulting convex quadratic has maximum at $\chi=0$ or $a$, so

$$j_X\le A-\min(aA,1.5a(A-a))\le A-1.5ab'.$$

For $a>2/3$ use $\chi\le a$ first, obtaining $j_X\le a$. Since $b'\le A/2\le1/2$, the analogous bound on $j_Y$ using the swap cap $1-a$ on its exterior degree gives $j_Y\le b'+(1-1.5b')(1-a)=1-a-b'/2+1.5ab'$.

* For $a>2/3$ the left side of (2) is at most $1+a+b'/2$.
* For $1/3\le a\le2/3$ it is at most $1+A+b'/2-1.5ab'$.
* For $a\le1/3$ and $A\ge2/3$, the convex quadratic bound gives $j_X\le A-a/2$, so the left side is at most $1+A+(b'-a)/2$.
* For $a\le1/3$ and $A\le2/3$, use $j_X\le A-1.5ab'$ and $j_Y\le A-ab'$ from the quadratic bounds. The left side is at most $2A+a+b'-4ab'\le2A+1/3$ by separate affinity on $[0,1/3]^2$.

To sum, use ratios $\alpha,\beta$ at a hole as in the [removal lemma](quarter-removal.md). The crossing degrees on its lines are $\alpha a$ and $\beta b'$. Average $j_X,j_Y$ on the respective edges of those lines, using zero if absent. Bound (2) persists under averaging and holds with an absent term set to zero, since $a+b'\le A\le1$. By the expansion $E=T(B)-1+2\int_X J_X+2\int_Y J_Y$ and $h=\int_H(\alpha+\beta-1)$, the loss $\gamma h-E$ is bounded below by the integral over $H$ of

$$4-2(a+b'-1.5ab')-2t-2\alpha(t+\bar j_X)-2\beta(t+\bar j_Y)+\gamma(\alpha+\beta-1).$$

For fixed averages this is affine in the ratios. Use $a+b',\bar j_X,\bar j_Y\le A$ and, at $(1,1)$, also (2). The resulting lower bounds for the integrand are

| Ratios | Lower bound |
|---|---|
| $(0,0)$ | $\ell_0=4-2x-\gamma$ |
| $(1,0),(0,1)$ | $\ell_1=4-4x$ |
| $(1,1)$ | Both $\ell_2=4-6x+\gamma$ and $\ell_3=2-2A-6t+\gamma$ |

## 4. Paying for the first $s+1$ steps

We prove $(1+w)y\ell_i>\gamma v$ for $i=0,1$ on $[u,L]$, for $i=2$ on $[u,2u]$, and for $i=3$ on $[2u,L]$. For fixed $u$ these expressions are separately concave in $y,w$, so it suffices to check endpoints, with $0\le w\le1/2$.

* At $y=u$ we have $x=u+(1+u)uw$. Thus $(1+w)\ell_0,(1+w)\ell_2$ are at least $4-2u-\gamma,\ 4-6u+\gamma$, respectively. Indeed the extra terms have signs given by $4-2u-\gamma-2(1+w)(1+u)u$ and $4-6u+\gamma-6(1+w)(1+u)u$, both positive. Both lower bounds exceed $\rho v$ since $\rho\le3.4$. Their mean handles $\ell_1$.
* At $y=2u$ we have $\ell_2\ge\ell_3$ since $A\le.5$. Using $\gamma\ge2u$ gives $2(1+w)\ell_3\ge4-4u$ at $w=0$ and at least $3(2-3u-6u^2)$ at $w=.5$. Both exceed $3.4v$.
* At $y=L$ we have $(1+w)L\ell_0\ge.68(2-.634)>.634$. For $\ell_1$ the two endpoint values of $(1+w)L\ell_1/u$ are $6.4L$ and $6L(.6+.8u)$. Both exceed $3.4v$, the latter by $.2+2.44u-7.68u^2>0$.
* At $y=L$ the difference $((1+w)L\ell_3-\gamma v)/u$ is
  $$(1+w)L[3.2-(2+6L)w]+\rho[(1+w)L-v].$$
  At $w=0$ this is $3.2L-.6u\rho>0$. At $w=.5$ it is at least
  $$1.5L(-.8+4.8u)+2.9(.5-1.4u)=.25+5.06u-11.52u^2>0.$$

The hole mass is $t=yuw$. Thus each of the first $s+1$ steps contributes strictly more than $\gamma vu/(s+1)$ to (1). The others contribute nonnegative amounts by the signed removal lemma. This is a contradiction. Consequently $Q\le4s-2$, as required.

The arithmetic controls in `make one-below` test instances of the crossing and endpoint comparisons. The proofs above use inequalities over their full ranges.

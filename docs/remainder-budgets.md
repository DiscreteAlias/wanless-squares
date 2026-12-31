# Which components could violate the linear bound?

[Quadratic order bound](uniform-components.md) · [One-third paper](Wanless-Third.pdf) · [Direct checks](../checks/remainder_budgets.py)

Consider any simple $d$-regular bipartite graph maximizing four-cycles. Sizes here always count vertices **per shore**. Discard complete $K_{d,d}$ components and let $b$ be the remaining size. Call a remaining component **small** if its size is below $2d$ and **large** otherwise.

The [later argument using the five-eighths theorem](component-pairs.md) strengthens the count to two. The proofs below retain their weaker hypotheses.

**Results for review.** There are [at most four noncomplete components](#4-a-bound-independent-of-degree-on-how-many-components-remain) in total. The small components together have size strictly below $3d$. There are at most two. For any nonempty collection of large components, write the individual sizes as $(k_i-u_i)d$ with integer $k_i$ and $0<u_i<1$. Then

$$\sum_i u_i<2/3.$$

In particular a violation of $b<3d$ requires a large connected optimizer, and every such component must have size strictly greater than $7d/3$. The bounds below use the analytic [one-third theorem](Wanless-Third.pdf#page=1) and the [general construction](component-deficit.md#an-explicit-reduction-for-every-remainder). They do not require the later interval calculations.

## 1. A discrete upper bound on growth

Write $\mathcal M(n,d)$ for the optimal fourth trace $\Phi(A)=\operatorname{tr}((AA^\top)^2)$ of a binary biadjacency matrix. Regularity gives $\Phi=4C_4+nd(2d-1)$. Define for integers $d\ge1,t\ge0$

$$G_d(t)=\mathcal M(d+t,d)-d^4=\mathcal M(d+t,t)-t^4.$$

The second equality holds by bipartite complementation. Only the constant singular direction changes in absolute value. For **all** $t\ge1$ we have

$$\boxed{G_d(t)-G_d(t-1)\le d(2t-1)^2.} \tag{1}$$

Work in ordinary counts. Take a degree-$t$ optimizer of side $n=d+t$ with $S$ squares. For an edge $ij$ put $p_{ij}=t^2-(AA^\top A)_{ij}$. This is the number of holes in $N(j)\times N(i)$. The edge is in $(t-1)^2-p_{ij}$ squares. Let $h$ be the mean of $p_{ij}$ on edges, so $4S=nt[(t-1)^2-h]$.

Delete both endpoints of a uniform edge $ij$. By uniform marginals the expected square loss is $4S/n-[(t-1)^2-h]$, subtracting the intersection once. The remaining excessive lines, of degree $t$ instead of $t-1$, are the $d$ nonneighbors on each shore. The rectangle between them has $dt-p_{ij}$ edges by inclusion-exclusion. A matching of size at least $d-p_{ij}/t$ exists by decomposing the original regular graph into $t$ perfect matchings and restricting them.

Delete a maximum matching there. If excessive lines remain, there are no edges between them. For an excessive row and column choose a row adjacent to the column. It has degree $t-1$, so it misses some neighbor of the excessive row. Delete those two edges and join the two intermediate vertices. The intermediate vertices keep degree $t-1$, and the excessive pair is corrected. Repeat until regular. This uses at most $d+p_{ij}/t$ deletions altogether, each costing at most $(t-1)^2$ squares even in the updated matrix.

Put $L=4S/n-[(t-1)^2-h]+(d+h/t)(t-1)^2$. The smaller optimum has at least $S-L$ squares. Converting back to trace gives

$$
\begin{aligned}
G_d(t)-G_d(t-1)
&\le 4L+nt(2t-1)-(n-1)(t-1)(2t-3)-t^4+(t-1)^4\\
&=d(2t-1)^2-4h(1-1/t).
\end{aligned}
$$

This proves (1), including $t=1$.

## 2. Small components cannot together reach side three

Normalize size by $d$ and trace by $d^4$. Write $G(x)=G_d(xd)/d^4$ on this grid. Any union of components is itself optimal at its order, or we could replace it. The normalized deficit $D$ is normalized side minus normalized trace. It is additive and nonnegative by the singular value bound. It is below $9/20$ on every optimizer by the general construction.

A small component has side $1+x$ for $0<x<1$ and deficit $x-G(x)\ge x-x^3$. Indeed in the complement the squared nonconstant singular values sum to $x$ and are at most $x^2$. For $x\ge1/2$ concentration also gives $G(x)\le x^4+x^2(1-x)^2$, since the remaining sum after filling the first slot is $x-x^2\le x^2$.

Suppose two small components have offsets $a\ge t>0$ and $a+t\ge1$. Put $u=1-a$, so $0<u\le t$. Telescoping (1) gives

$$G(t)-G(t-u)<4t^2u\le4a^2u.$$

But $1-G(a)\ge u(1+a+2a^3)>4a^2u$ since $1+a+2a^3-4a^2=(1-a)(1+2a-2a^2)$. Replacing the pair by two complete units and an optimizer of side $1+t-u$ strictly increases the score. Thus any two offsets sum to **less than one**. Their sum must also exceed $1/3$, by applying the one-third theorem to that union.

If three small components existed with offsets $a\le t\le c$, we would have $1/6<t\le c<5/6$ and $a\le t<1/2$. Writing $f(z)=z-z^3$, we have $f(a)+f(t)\ge f(1/3)=8/27$ by reducing the arguments to sum $1/3$ and using concavity. Also $f(c)\ge35/216$ by the endpoints. Their sum exceeds $9/20$, a contradiction. This proves the assertion about small components.

## 3. Remainders above one third

For any union with side $q+x$ and $0<x<1$, the squared singular values are at most one and sum to $q+x$. Hence $D\ge x(1-x)$, by concentrating this sum.

Consider two disjoint unions of noncomplete components from the same optimizer with respective remainders $x,y>1/3$. We claim $x+y>4/3$. If $s=x+y\le1$, their combined deficit is at least

$$x(1-x)+y(1-y)\ge 2/9+(s-1/3)(4/3-s).$$

This follows by concavity at fixed sum. The [construction](component-deficit.md#an-explicit-reduction-for-every-remainder) on the combined order costs at most $s-s^4-2(1-s)^4$ since $s\ge2/3$. The lower bound minus that upper bound is zero at $2/3$, has derivative $2/9$ there, and has positive second derivative $-2+12s^2+24(1-s)^2$. This contradicts optimality. Thus $s>1$. The union has side above two and no complete component, so the one-third theorem requires $s-1>1/3$.

Every large component has remainder above $1/3$ by the same theorem. Successively combining them therefore subtracts one at every addition of two remainders. The final remainder is $1-\sum_i u_i>1/3$, as claimed. This argument also applies to collections that include a small component whose remainder exceeds $1/3$.

## 4. A bound independent of degree on how many components remain

**Theorem for review.** Every optimizer has **at most four** components other than complete components. This bounds the number of components, not their sizes. A single connected optimizer of sufficiently large side could still violate $b<3d$.

Call a noncomplete component with remainder $x>1/3$ a member of the first group. For such a component its side is $k-u$ in normalized units, $k\ge2$ integral and $0<u=1-x<2/3$. By Section 3 the shortfalls $u$ add for every subcollection. We show that there are at most three members of this group.

All other noncomplete components are small by the one-third theorem. If there is a large component, at most one of these others is possible. Indeed let its remainder be $x>1/3$, and suppose a small component has offset $t\le1/3$. If $u=1-x\le t$, round the large component up to complete units and shrink the small side to $1+t-u$. This gains at least $u+xu$ on the large component by the spectral bound. It costs less than $4t^2u$ by (1), impossible. Thus $x+t<1$. Now two such small offsets $s,t$ would have $s+t>1/3$ by Section 2, so Section 3 would imply $x+s+t>4/3$, impossible. Without a large component Section 2 suffices by itself.

### 4.1. Removing units down to a side below one

Throughout the rest of the proof $D$ refers to the normalized deficit of an optimizer on side $k-u$, with $v=1-u$. The construction gives

$$D\le v-v^4=3u-6u^2+4u^3-u^4.$$

We use the analytic removal lemma of [Peeling, pp. 3–5](earlier/Wanless-Peeling.pdf#page=3). No finite sampling inequalities are used. If $Z=D/(2-u)\le1/8$ and $v^2\ge g(Z)$ where $g(t)=(2+4t)t$, then

$$D\ge v-v^4-g(Z)vu. \tag{2}$$

For clarity, delete $k-1$ heaviest whole unit squares successively, with their rows and columns. At current side $N$ let $e=N-|A|$ be the missing degree, where edge mass is divided by $d^2$. Call the current normalized trace $T$. Before each deletion we have

$$N-D-g(Z)e\le T\le(1-t)(N-e),$$

where $t$ is the hole mass in the heaviest unit. The upper bound follows by padding the two neighborhoods at any three-walk entry to unit size. The lower bound holds initially. These bounds give $t\le Z$, since $N\ge2-u$, $Z+g(Z)<1$, and $N-e>0$ by the lower bound. If $h$ is the signed change in $e$, the deletion loses at most $1+g(Z)h$ in trace. Indeed the removal lemma gives $1+g(t)h$ for $h\ge0$ and $1+2(1-t)h$ for $h<0$. This propagates the lower bound.

On the final side $v$ one has $e\ge v-v^2=vu$ and $T\le v^2(v-e)$ by the neighborhood area bound. Consequently $v-D\le T+g(Z)e\le v^4+g(Z)vu$, proving (2).

Two consequences will be useful.

* For $0<u\le.10$, we claim $D\ge3u-9u^2$. Otherwise $Z<z=(3u-9u^2)/(2-u)\le1/8$ by monotonicity, and $v^2>5/16$. We have $vg(z)/u\le3$, since
  $$(2-u)^2(3-vg(z)/u)=3u(3u-2)(36u^2-34u-1)\ge0.$$
  Thus (2) gives $D\ge v-v^4-3u^2\ge 3u-9u^2$, a contradiction.
* For $.10\le u\le.30$ we have $D\ge\min\{(2-u)/8,v-v^4-(5/16)vu\}$, by using (2) whenever $Z\le1/8$. Here $v^2\ge.49>5/16$. The second expression is concave on this range. Both terms exceed $.21$ at both endpoints. For $.30\le u<2/3$, use $D\ge u(1-u)\ge.21$.

In particular,

$$D\ge 3u-9u^2\quad(0<u\le.10),\qquad D\ge.21\quad(.10\le u<2/3). \tag{3}$$

For two coexisting shortfalls $p\ge q$ with $p\le.10$, apply (3) separately and the construction to their sum $A=p+q$. With $r=q/p$ this requires

$$9\frac{1+r^2}{(1+r)^2}\ge 6-4A+A^2. \tag{4}$$

Both sides decrease in their respective variables on this domain. Using $A\le.20$ first forces $r<.43$. Then $A<.143$ forces $r<3/8$. When $A\le.052$ we even get $r<.31$. Each implication follows by substituting the proposed upper bounds for $A$ and $r$. We need an estimate in the other direction to exclude three very different shortfalls.

### 4.2. A row or column with substantial deficit

Consider any optimizer on side $N=k-u$ for integer $k\ge2$ and $0<u\le.35$. For rows let $p_{ij}$ be the mass of their common neighbors. Define the row deficit $D_i=\int_j p_{ij}(1-p_{ij})$ and use the transposed definition for column deficits. Vertex masses, including all integrals, are $1/d$. Thus $\int D_i=D$, since $\int_j p_{ij}=1$ and the integral of $p_{ij}^2$ over both indices is the normalized trace.

We claim that the maximum $\delta$ over **both** shores satisfies

$$\delta>\tfrac34\min(u,.10). \tag{5}$$

Suppose otherwise, so $\delta\le.075$. For two rows $i,j$ we have

$$p_{ij}(1-p_{ij})\le D_i+D_j.$$

Indeed $1-p$ is half the mass of the symmetric difference of neighborhoods. Integrate its triangle inequality through a row $l$ over columns common to $i,j$ and over $l$ adjacent to the chosen column. On the two right terms enlarge the column set to the neighborhood of $i$ or $j$, respectively. This proves the inequality, and likewise on columns.

Every overlap is below $1/5$ or above $4/5$, since $2\delta<4/25$. The high relation is transitive by the triangle inequality, hence partitions each shore into classes. For a row class of mass $r$ and each row $i$ in it,

$$|r-1|\le\int_j \min(p_{ij},1-p_{ij})\le5D_i/4.$$

Thus $.9<r<1.1$, and summing by row mass gives $\sum |r-1|\le25D/18$. As $D<.45$ and $N=k-u$, the number of classes differs from $k$ by at most $25D/18+u<.625+.35<1$. There are exactly $k$, on either shore.

For a column write $l_R$ for its mass of neighbors in row class $R$. Its deficit, written as the integral of $1-p_{ij}$ over its pairs of neighbors, is at least $(4/5)(1-\sum_R l_R^2)$. Since $\sum_R l_R=1$, the largest $l_R$ exceeds $.9$. Assign the column there. The assignment uses every row class. Indeed for any row $i$ the integral of $p_{ij}$ over other classes is at most $5D_i/4$, whereas each column neighbor assigned elsewhere contributes more than $.9$ per unit. The same assignment test applies in reverse. Two columns assigned together overlap in mass at least $2(.9)-1.1=.7$, and two assigned differently overlap in mass at most $.2$. The groups of assigned columns are therefore exactly the column classes. Each row sends less than $(5/4)\delta/.9<.11$ outside its matched column class, so that class must also be its reverse assignment.

Let $B$ be the largest mass sent outside the matched blocks by any line. By both assignment tests $B\le5\delta/4<.1$. Distinct-class overlaps are at most $2B$. Counting pairs of a line's neighbors in and out of its assigned class gives

$$\delta\ge 2B(1-B)(1-2B).$$

The right side increases through $.1$ and at $1/16$ exceeds $.075$. Thus $B<1/16$ and $\delta\ge(105/64)B$.

Write $r,c$ for the paired class masses, $H$ for total missing mass inside the blocks, and $w$ for total edge mass outside. Then

$$w=N-\sum rc+H\ge (1-B)u.$$

For the last inequality, each block with $r<1$ requires at least $c(1-r)$ incoming mass, $c\ge1-B$ since each matched row sends at least that much inside, and $\sum(1-r)=u$. Transpose to have $\sum r^2\ge\sum c^2$. It follows that $\sum r^2-N\ge\sum rc-N=H-w$.

Put $Q=\iint_{\rm different}p_{ij}$ over ordered pairs of rows from different classes. Integrating by columns gives $Q\ge2(1-B)w$, by counting the two orders of an inside and an outside neighbor. Over pairs from the same class, $\iint_{\rm same}(1-p_{ij})=\sum r^2-N+Q$. If $h_j$ is the mass missing inside row $j$'s block, then $1-p_{ij}\le B+h_j$ on these pairs. Hence their contribution to $D$ is at least $(1-B)(\sum r^2-N+Q)-.22H$, since $1-p_{ij}<.2$ and $r<1.1$. Different classes contribute at least $(1-2B)Q$. Combining,

$$
\begin{aligned}
D&\ge(1-B)(H-w)+(2-3B)Q-.22H\\
 &\ge3(1-B)(1-2B)w\\
 &\ge3(1-B)^2(1-2B)u\ge(3-12B)u.
\end{aligned}
$$

If $u\le.10$, then $12B\le(768/105)\delta\le(576/105)u<5.6u$, contradicting the construction $D\le3u-5.6u^2$. If $.10\le u\le.35$, then $12B\le(768/105)(.075)<.55$ while $u(6-4u+u^2)\ge.561$ by monotonicity. Again this contradicts $D\le v-v^4$. This proves (5).

### 4.3. Trimming at fixed degree

Let $k\ge5$, $N=k-u$, $0<u\le.35$. We can decrease this order by one vertex per shore, keeping degree $d$, for a loss in normalized trace of at most

$$\frac1d\left[4-\frac32\min(u,.10)\left(1-\frac2{4-u}\right)\right]. \tag{6}$$

Take an optimizer and orient a line attaining (5) as row $i$. Delete it and a uniformly random **nonneighbor** column $j$. In ordinary counts a row with deficit $D_i$ lies in $[d(d-1)^2-d^3 D_i]/2$ squares, by summing its edge incidences. Hence the total immediate loss is at most $d(d-1)^2-d^3\delta/2$.

The deficient rows and columns number $d$ each. Fill a maximum matching on zeros between them. At most $P_{ij}/d$ pairs remain deficient, where $P=AA^\top A$ uses ordinary counts. Indeed a uniform pairing encounters that many ones in expectation. For any remaining deficient pair $x,y$ choose a row missing column $y$ in the smaller matrix. Such a row exists and is full, since the current deficient sets span only ones. It has a neighbor missed by $x$ since $x$ has degree $d-1$. Delete that edge and add the two cross edges. The intermediate lines stay full, and each pair costs at most $(d-1)^2$ squares.

The sum of $P_{ij}$ over nonneighbors of $i$ is $d^3\delta$, by the row version of the neighborhood count. Thus $\mathbb E P_{ij}=d^2\delta/(N-1)$. Including the repeated-vertex term $d(2d-1)$, the expected loss in ordinary trace is at most

$$d(2d-1)^2-2d^3\delta\left(1-\frac2{N-1}\right).$$

Here the cost of each repair was relaxed to $d^2$ squares, and $4d(d-1)^2+d(2d-1)\le d(2d-1)^2$. Since $N\ge5-u$, (5) and division by $d^4$ prove (6).

### 4.4. At most three remainders above one third

Suppose three shortfalls $a\ge b'\ge c$ are all at most $.10$. Write $X=a+b'$ and $S=X+c$. By (4), $b'<3a/8$ and $c<3b'/8$, so $b'+c<.052$. In turn $c<.31b'$ by (4), giving $S<.10[1+(3/8)(1+.31)]=.149125<.15$. The first two together have side $K-X$ with $K\ge5$, since by Section 2 they cannot both be small.

Trim that union by $cd$ steps, using the optimum at each order. The successive shortfalls $u$ lie between $X$ and $S$. Thus $\min(u,.10)\ge a$, and the coefficient subtracted from four in (6) exceeds $\tfrac32(1-2/3.85)a>.72a$. Rounding the third component up to complete units gains $c+D_c\ge4c-9c^2$ by (3). Optimality requires $9c>.72a$. Hence $y=c/a>.08$ and $x=b'/a>8/31$.

The function $(1+x^2+y^2)/(1+x+y)^2$ decreases in each variable on $[0,3/8]^2$, by differentiation. Substituting the last two lower bounds gives

$$\frac{a^2+(b')^2+c^2}{S^2}<\frac{644469}{1075369}<.60.$$

But applying (3) separately and the construction to the union requires this ratio to be at least $(6-4S+S^2)/9>.60$. Hence at most two shortfalls are at most $.10$.

At most two exceed $.10$ because $3(.21)>.45$. If four members of the first group coexist, take the smaller $a$ of the two shortfalls above $.10$ and the two remaining shortfalls $b'\ge c$ at most $.10$. Then $a<1/3$ by Section 3. The two remaining deficits sum to less than $.45-2(.21)=.03$. Since $3t-9t^2\ge2.1t$ for $t\le.10$, we get $b'+c<1/70$ and $c<3/770$ by $c<3b'/8$.

Trim the union with shortfalls $a,b'$ by $cd$ steps as before. Again $K\ge5$, and now $.10<u<1/3+1/70<.35$ throughout. Comparing (6) with rounding the last component up gives

$$c\ge\frac{.15}{9}(1-2/3.65)=\frac{11}{1460}>\frac3{770},$$

a contradiction. Thus there are at most three members of the first group. Together with the small-component argument this proves the bound of four.

## 5. Reproduction and scope

Run `make remainder-budgets`. The [standard-library tests](../checks/remainder_budgets.py) use cyclic and switched examples for $2\le n\le13$ at each nontrivial degree. They recompute the scores and degrees before and after each edit, checking the expectation bounds over all 7,462 choices of an edge and all 7,462 choices of a nonedge in the test collection. Both indirect repairs occur. They also check rational inequalities from the argument. The graph tests involve selected matrices and do not certify optimality.

The component count in Section 4 complements the [order bound](uniform-components.md). Neither result bounds the side of a single large component by a fixed multiple of the degree. The linear thresholds and the [sharp connected comparison](connected-period.md#4-a-sharper-question-for-small-orders) remain open in general.

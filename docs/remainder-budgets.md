# Which components could violate the linear bound?

[Quadratic order bound](uniform-components.md) · [One-third paper](Wanless-Third.pdf) · [Direct checks](../checks/remainder_budgets.py)

Consider any simple $d$-regular bipartite graph maximizing four-cycles. Sizes here always count vertices **per shore**. Discard complete $K_{d,d}$ components and let $b$ be the remaining size. Call a remaining component **small** if its size is below $2d$ and **large** otherwise.

**Results for review.** The small components together have size strictly below $3d$. There are at most two. For any nonempty collection of large components, write the individual sizes as $(k_i-u_i)d$ with integer $k_i$ and $0<u_i<1$. Then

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

Consider disjoint unions of noncomplete components with respective remainders $x,y>1/3$. We claim $x+y>4/3$. If $s=x+y\le1$, their combined deficit is at least

$$x(1-x)+y(1-y)\ge 2/9+(s-1/3)(4/3-s).$$

This follows by concavity at fixed sum. The [construction](component-deficit.md#an-explicit-reduction-for-every-remainder) on the combined order costs at most $s-s^4-2(1-s)^4$ since $s\ge2/3$. The lower bound minus that upper bound is zero at $2/3$, has derivative $2/9$ there, and has positive second derivative $-2+12s^2+24(1-s)^2$. This contradicts optimality. Thus $s>1$. The union has side above two and no complete component, so the one-third theorem requires $s-1>1/3$.

Every large component has remainder above $1/3$ by the same theorem. Successively combining them therefore subtracts one at every addition of two remainders. The final remainder is $1-\sum_i u_i>1/3$, as claimed. This argument also applies to collections that include a small component whose remainder exceeds $1/3$.

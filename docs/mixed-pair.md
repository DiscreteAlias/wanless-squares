# The only possible companion to a large component

[Two-component bound](component-pairs.md) · [Nonedge trimming](remainder-budgets.md#43-trimming-at-fixed-degree) · [Certificate layout](../intervals/five-eighths/README.md#mixed-pair) · [Scalar and edit checks](../checks/mixed_pair.py)

**Theorem for review.** Consider any simple $d$-regular bipartite four-cycle maximizer, with $d>0$. Remove all $K_{d,d}$ components. If two components remain, their sides in units of $d$ are
$$
 k-p,\quad 1+t,\qquad
 k\ge3\text{ integral},\quad 1/22<p<3/8,\quad
 0<t<\min(.045,p-1/22).
$$
Thus every possible second component has fewer than $1.045d$ vertices per shore. In particular the case in which the smaller component is near two is excluded. This leaves open a single large component and the indicated mixed pair.

Use the normalization of the [pair proof](component-pairs.md). The deficit $D$ is normalized side minus normalized trace. A component or a union of components must itself be optimal. Define
$$
 f(a)=1-a-(1-a)^4-a^4,\qquad H(q)=3q(1-q)^2.
$$
For an optimizer on side $k-p$, $k\ge3$, $1/22\le p\le3/8$, we first prove
$$
 \boxed{D>B(p):=f(p+h)-H(h)+.15(p-.3025)_+,\quad h=\min(p/5,.02).} \tag{1}
$$

## 1. A deficit bound for all quotients

Throughout, $B(p)<.41$. Up to $p=.10$, use $f(a)\le3a$ at $a=p+h\le.12$. Above this, $h=.02$. Through $p=.3025$ the tangent at $1/3$ bounds $f(a)$ by $37/81+(a-1/3)/27\le11/24$, from which we subtract $H(.02)$. For $p\ge.3025$ take the tangent of $f(a)+.15(a-.3225)$ at $a=.36$. Its slope is $.011952>0$ and the value of the tangent at $.395$ minus $H(.02)$ is $.403851$. These tangent bounds use $f''\le-6$.

Suppose $D\le B(p)$. Delete $k-2$ heaviest whole unit squares with their lines. At every stage write $N$ for side, $e=N-|M|$ for deficiency using edge mass $|M|$, $Z$ for maximum missing mass of a deleted unit so far (initially zero), and $K=MM^\top M$ with integrated products. We have
$$
 Z\le.16,\quad K\le1-Z,\quad e\le D,\quad T(M)\ge N-D-2.64Ze .
$$
Indeed before each deletion $N\ge3-p\ge21/8$. By padding neighborhoods to unit size the next missing mass $w$ gives $T\le(1-w)(N-e)$. Combining with the lower bound gives $w\le D/N<.16$ since $1-2.64Z>.16$ and $N-e>0$. The cap $1-w$ passes to the restriction. Reprice the entire prefix at $2.64$ times its new maximum. On each increase of deficiency, the [quarter removal lemma](quarter-removal.md) allows this since $2+4w\le2.64$. On decreases its second price $2(1-w)$ is larger, giving the required direction. The signed increments telescope. At the new side, still denoted by $N$, the inherited cap gives
$$
 (1-3.64Z)e\le D-NZ,
$$
so $e\le D$ since $N\ge13/8>3.64D$. This proves the induction from the empty prefix.

At $N=2-p$ use the [mixed comparison](../intervals/five-eighths/README.md#mixed-pair). On $0\le e\le.41$, $0\le Z\le.16$ and $K\le1-Z$ it gives
$$
 T(M)< N-B(p)-2.64Ze,
$$
a contradiction. This proves (1). The argument uses **one** sampling comparison and the quarter removal lemma, independently of the earlier five-eighths assembly.

## 2. A cheaper way to decrease the order

Suppose $N=k-u$, $k\ge3$, $0<u\le3/8$ on the grid, and set $m=\min(u,.10)$. From an optimizer we can remove one vertex per shore and restore degree $d$ with trace loss at most
$$
 (4-1.2m)/d. \tag{2}
$$
Use the [deficit estimates (3) and (5)](remainder-budgets.md#41-removing-units-down-to-a-side-below-one), so $D\ge2.1m$ and the largest line deficit on either shore satisfies $\delta>.75m$. For (5) the earlier range ends at $.35$. Its only use of that endpoint is to force the number of classes to equal $k$. The required inequality is still strict since $25D/18+u<(25/18)(9/20)+3/8=1$. The final monotonicity estimate there holds through $3/8$ as well.

For clarity let $P=AA^\top A$ use **ordinary counts**. For a row $i$ of the original regular matrix,
$$
 \delta_i=d^{-3}\sum_{a} c_{ia}(d-c_{ia}),\qquad
 c_{ia}=|N(i)\cap N(a)|
$$
where $N(i)$ here denotes a neighborhood. Write $\delta'_j$ for a column deficit. With vertex masses $1/d$ each list integrates to $D$. Also $\sum_{j:\,ij\notin A} P_{ij}=d^3\delta_i$.

Remove the endpoints of a nonedge $ij$ and use the [fixed-degree repair](remainder-budgets.md#43-trimming-at-fixed-degree). The number of squares lost immediately is $d(d-1)^2-d^3(\delta_i+\delta'_j)/2$, since none uses both endpoints. At most $P_{ij}/d$ indirect repairs are needed after a maximum matching, each costing at most $d^2$ squares. Including the change $d(2d-1)$ in the repeated-vertex term, the trace loss in units of $d^3$ is bounded by
$$
 4-2(\delta_i+\delta'_j)+4P_{ij}/d^2 .
$$
This retains the deficit at the second endpoint.

* For $21/8\le N\le4$ take a uniform nonedge. Both endpoints have uniform marginals. The expected saving from four in this bound is $4D(N-2)/(N(N-1))\ge8.4m(N-2)/(N(N-1))>1.2m$, where the last inequality is equivalent to $(4-N)^2<2$.
* For $N\ge4$, orient a line attaining $\delta$ as a row and choose a uniform nonneighbor column. These columns have total integrated deficit at least $D-\delta$, since the neighbors have mass one. The expected saving is at least
  $$
    2\left[\delta\left(1-\frac3{N-1}\right)+\frac{D}{N-1}\right]
    \ge (1.5-.30/(N-1))m\ge1.4m .
  $$

In either case at least one repair attains the asserted bound. Divide by $d$ to pass from units of $d^3$ to units of $d^4$.

## 3. Excluding a companion near two

By [the pair theorem, Section 4](component-pairs.md#4-what-a-failure-would-require), the case to exclude has sides $k-p,2-q$ with $0<q<1/22<p$ and $p+q<3/8$. The small component has deficit at least $H(q)$. Indeed complement it to degree $1-q$ and apply the one-third theorem at ratio $q/(1-q)<1/21$. This splits off a complete block of side $1-q$. Complement the remaining unit to degree $q$ and bound its trace by $q^3$ using the singular values. Thus the original small component has trace at most $1+(1-q)^4-q^4+q^3$.

Round the small component up to two complete units. The trace gain is at least $q+H(q)=4q-6q^2+3q^3$. Trim the large component by $qd$ steps using (2), taking an optimum at each intervening order. Every shortfall lies between $p$ and $p+q$. Hence optimality forces
$$
 4q-6q^2+3q^3\le(4-1.2\min(p,.10))q,\qquad q>h .
$$
On the other hand, the [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) at combined shortfall $p+q$ bounds the total deficit by $f(p+q)$. For $0\le z\le q$ and $a=p+z$,
$$
 \frac{d}{dz}\big(f(p+z)-H(z)\big)=-12p+12a^2-8a^3-9z^2<0,
$$
since $a<2p$ and $a<1/2$. The deficit of the large component would be at most $f(p+q)-H(q)<B(p)$, contradicting (1).

## 4. The remaining small offset

Now $0<t<\min(.17,p-1/22)$ by the pair proof. Suppose $t\ge.045$. Write $s=p-t\le.33<1/3$. For this comparison we may use $h_0=.02$ in the lower bound (1) even if $h<h_0$. Indeed the derivative in Section 3 is negative for $0\le z\le.02$, since $z<p$ and $p+z<1/2$. The union has deficit at most $f(s)-s^4$ by taking shorter lengths $1-s,s,s$ in the subtraction construction. The small component costs at least $t-t^3$ by the complement singular value bound. By (1) we would need
$$
 f(p+h_0)-H(h_0)+.15(p-.3025)_++t-t^3-f(s)+s^4<0 .
$$
The left side increases with $t$ since its derivative is $4(1-s)^3-8s^3-3t^2>0$. It decreases with $p$ since $f''\le-6$ and hence its derivative on either piece is at most $-6(h_0+t)+4s^3+.15<0$. At $p=3/8$, $t=.045$ its value is $57123/800000000>0$. This proves the theorem.

Run `make mixed-pair`. The three exact replays share the witness vectors. The [finite editing tests](../checks/mixed_pair.py) check both averaging arguments over 7,462 nonedges in a collection of regular matrices. The tests do not assume these matrices are optimal.

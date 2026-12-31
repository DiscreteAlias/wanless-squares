# At most two noncomplete components at every order

[Five-eighths theorem](five-eighths.md) · [Upper-half growth](upper-growth.md) · [Earlier component bounds](remainder-budgets.md) · [Rational verification](../checks/component_pairs.py)

**Theorem for review.** In any simple $d$-regular bipartite graph maximizing four-cycles, there is at most one component of side strictly between $d$ and $2d$ and at most one of side at least $2d$. All other components are $K_{d,d}$. Here $d>0$ and side counts vertices per shore. There is no restriction on the quotient or remainder.

This strengthens the earlier bound of four. The proof depends on the computer-assisted theorem through $5/8$. A single large connected component could still have side exceeding $3d$.

Use mass $1/d$ per vertex and divide fourth trace by $d^4$. The deficit $D$ is side minus trace in these units. It is additive and any union of components is optimal at its own size, since replacement preserves degrees. On every optimum $0\le D<9/20$ by the singular value bound and the [general construction](component-deficit.md#an-explicit-reduction-for-every-remainder). An optimum of side at least two containing no complete unit has fractional part strictly between $5/8$ and $21/22$, by the [five-eighths](five-eighths.md) and [near-one](twenty-two.md) theorems, including divisibility at the lower end.

## 1. Two small components

A small component has side $1+a$ with $0<a<1$ and trace $1+G(a)$ in [the growth notation](upper-growth.md). Consider two offsets $a\ge t>0$ and put $x=a+t$. By [the discrete upper bound and the rounding argument](remainder-budgets.md#2-small-components-cannot-together-reach-side-three), $x<1$. Indeed if $h=1-a\le t$ then $G(t)-G(t-h)<4t^2h<1-G(a)$, so two complete units and an optimum of side $1+t-h$ strictly improve the pair. Thus $x>5/8$ by the theorem on their union.

For $a\ge1/2$, [strict growth](upper-growth.md) gives
$$
 G(x)-G(a)>t^2>t^3\ge G(t).
$$
The last inequality uses the squared nonconstant singular values of the degree-$t$ complement. They sum to $t$ and each is at most $t^2$. If $a<1/2$, put $z=x-1/2>0$. Convexity at fixed sum gives
$$
 G(a)+G(t)\le a^3+t^3\le1/8+z^3
 <1/8+3z^2+2z^4=x^4+(1-x)^4\le G(x),
$$
where the last bound is the subtraction construction. In either case a complete unit and an optimum of side $1+x$ give a strict improvement.

## 2. A deficit bound with a separate price for the last deletion

For $0<p\le1/3$ write
$$
 v=1-p,\quad u=pv,\quad F(p)=v-v^4,\quad
 Z=\frac{\min(1/3,F(p))}{2-p},\quad g(t)=2t+4t^2,\quad W(p)=u g(Z).
$$
On side $k-p$, $k\ge2$ an integer, any optimum with $D\le1/3$ satisfies
$$
 \boxed{D\ge F(p)-W(p).} \tag{1}
$$
We always have $D\le F(p)$ by construction. Delete heaviest whole unit squares, with their lines, down to side $v$. Use the common price $\lambda=\min(g(Z),5/16)$ before the last deletion and $\mu=g(Z)$ at the last.

At side $N\ge2-p$ before a deletion write $M$ for the current matrix, $T$ for its trace, $e=N-|M|$ for its deficiency using edge mass $|M|$, and $t$ the missing mass of a heaviest unit. We have
$$
 N-D-\lambda e\le T\le(1-t)(N-e).
$$
The lower bound holds initially. The upper bound pads the two neighborhoods in each three-walk entry to unit size. In particular $N-e>0$ and $t\le D/N\le Z\le1/5$ because $1-\lambda>Z$. Before the last step $N\ge3-p\ge8/3$, so $t\le1/8$. Writing $h$ for the signed increment in $e$, we have $h\le t$ by the crossing degree caps. The [quarter removal lemma](quarter-removal.md) bounds the trace loss beyond one by $g(t)h$ for $h\ge0$ and $2(1-t)h$ otherwise. Since $g(1/8)=5/16$, this is at most $\lambda h$ on every earlier step. This proves the induction, including the empty prefix when $k=2$.

The last step costs at most $1+\mu h$ by the same signed inequalities. The side-$v$ square has deficiency $e+h\ge u$ and trace at most $v^2(v-e-h)$ by the neighborhood area bound. Therefore
$$
 D\ge F(p)+v^2(e+h-u)-\lambda e-\mu h .
$$
If $\mu\le v^2$, (1) follows since $\lambda\le\mu$. Otherwise $\lambda\le5/16<v^2$ and we claim $h\le Z\le u$. Indeed at $p\le13/50$ we would have
$$
 \mu\le g\big(1/[3(2-13/50)]\big)<(37/50)^2\le v^2 .
$$
For $13/50\le p\le1/3$ the product $p(1-p)(2-p)$ increases from $41847/125000>1/3$, proving the claim. Thus $(\lambda-v^2)e+(\mu-v^2)h\le(\mu-v^2)u$, proving (1) in the remaining case.

## 3. Two large components

In fact we exclude **any two** noncomplete components with respective sides $k-p,l-q$ for integers $k,l\ge2$ and $1/22\le q\le p<3/8$. This includes two large components by the interval theorems. The combined remainder is $1-p-q$ and must exceed $5/8$. Hence $p+q<3/8$ and $p,q\in[1/22,29/88]$.

Each deficit is at least $57/484$ by [the earlier bound (3)](remainder-budgets.md#41-removing-units-down-to-a-side-below-one). For $w\in[1/22,.10]$ use $3w-9w^2\ge57/484$, and thereafter use $.21$. Since the sum is below $9/20$, each is below $9/20-57/484<1/3$. Apply (1) separately. On the union let $s=p+q$. The [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) uses shorter lengths $1-s,s,\min(s,1-2s)$, so
$$
 F(p)-W(p)+F(q)-W(q)\le D_{\rm union}
 \le F(s)-s^4-\min(s,1-2s)^4 . \tag{2}
$$
The lower bound exceeds the upper by more than $11/10000$ throughout the closed triangle.

Here is the complete rational enclosure. Start with $[1/22,29/88]^2$. On $[a,b]\times[c,d']$ skip if $c>b$ or $a+c>3/8$. Otherwise set $s_0=a+c$, $s_1=\min(3/8,b+d')$. Concavity of $F$ makes $F(p)+F(q)-F(p+q)$ increasing in both variables. On the component interval $F$ is increasing, as $4(1-29/88)^3>1$. Hence $Z$ and $W$ are increasing too. A lower bound for the gap in (2) is
$$
 F(a)+F(c)-F(s_0)+s_0^4+\min(s_0,1-2s_1)^4-W(b)-W(d').
$$
Accept if this exceeds $11/10000$, else bisect the longer side, splitting the first on ties. The [exact check](../checks/component_pairs.py) accepts 293 rectangles, skips seven and reaches depth 25. This contradicts (2).

## 4. What a failure would require

Discard all complete units. If a large component remains, write its side as $k-p$, $k\ge3$, $1/22<p<3/8$. The only possible companion is one small component of side $1+t$. The following argument gives two possibilities for a mixed pair. The [subsequent trimming and trace comparison](mixed-pair.md) excludes the second and sharpens the first to $t<.045$.

* If $t<p$, the union has remainder $1-p+t$, so $p-t>1/22$. In fact **$t<.17$**. Put $v=1-p$. Singular value concentration gives deficit at least $v-v^2$ on the large component and $t-t^3$ on the small one. The union has deficit at most $v+t-(v+t)^4$. Thus $(v+t)^4-t^3\le v^2$. For $t\ge.17$ the difference of the two sides increases with both $v$ and $t$ since $4(v+t)^3>2$ and $t<3/8$. It is already positive at $v=5/8,t=.17$.
* If $t\ge p$, the union has remainder $t-p>5/8$ by divisibility and the interval theorem. Now $0<1-t<3/8-p$. Section 3 forces **$1-t<1/22$**.

In particular, full disconnection at all degrees and orders is equivalent to excluding a connected optimum of side at least two. One direction is immediate. For the other, Section 1 leaves at most one small component, and every larger component is itself optimal at its own order. This reduction does not settle the connected case. A surviving mixed pair would also violate the proposed bound $b<3d$ for the total number of vertices per shore outside complete components.

Run `make component-pairs` for the enclosures and scalar checks. The earlier removal and rounding inputs have their own [checks](verification.md). All these are arguments for review.

# Two linked intervals for the square problem

[Exact comparisons](../intervals/paired-transfer/) · [Rational constants](../intervals/paired-transfer/scalars.py) · [Results and dependencies](intervals.md)

**Uniform transfer theorem for review.** Let $n=qd+r$, $q\ge2$, $0<r<d$ be integers and put

$$a=r/d,\qquad Y=[3/8,2/5],\qquad X=[5/7,8/11].$$

If $a\in Y\cup X$, every simple $d$-regular bipartite graph with the most four-cycles on $n$ vertices per shore is a disjoint union of $q-1$ copies of $K_{d,d}$ and the bipartite complement of **any** degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice works. In particular every winner is disconnected. In terms of the maximum fourth trace $\mathcal M$,

$$\mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r).$$

**Two successive reductions.** If $a\in X$, write $s=d-r$. The next side is $d+r=2r+s$ and $s/r=1/a-1$ runs over all of $Y$, in reverse order. Therefore

$$\boxed{\mathcal M(n,d)=qd^4+r^4-s^4+\mathcal M(d,s).}$$

To recover the maximizers, start with any degree-$s$ winner on side $d$, take its complement and adjoin $K_{r,r}$. Complement that entire graph and adjoin the $q-1$ outer complete components. This is a bijection up to independent row and column permutations. Each residual is connected because its side is less than twice its degree and has size strictly greater than a complete component. Thus both steps are reversible. The final problem can still have an unknown solution. For example $a=13/18$ leads to $5/13$, then to degree $5t$ at side $18t$ when $d=18t$.

This is a computer-assisted mathematical argument. The [two integer checks](../intervals/paired-transfer/) supply all 14 varying comparisons below. The only further numerical input is the [sharp comparison on side 8/3](thirds-terminal.md) with its own witnesses. The argument uses analytic lemmas in earlier papers. It requires neither the missing Bridge and Path numerical archives nor a classification in the intervening range. The degree-six Lean proof is separate.

## 1. The comparison score

Give each vertex mass $\lambda=1/d$, so line degrees are one. Use weighted sums on every index, including matrix products. Write $T(A)=\operatorname{tr}((AA^\top)^2)$ in these units, $K=AA^\top A$, and $|A|$ for edge mass. In ordinary units the trace is $d^4T(A)=4C_4(A)+nd(2d-1)$.

For each grid value $v$ let $G(v)$ be the degree-$v$ optimum of $T$ on side $1+v$, less $v^4$. By complementation the degree-one optimum there is $1+G(v)$. Our construction is feasible and scores $q+G(a)$. Work with **any** graph satisfying

$$\Delta=q+G(a)-T(A)\le\epsilon=10^{-9},$$

including negative $\Delta$. We retain the actual $G(a)$ for all comparisons of optimizers.

Let $g,b,h$ be as in the [table of checks](../intervals/paired-transfer/README.md#what-is-proved-by-the-weights). Use $l=g(a)$ on $Y$, $l=b(a)$ on $X$. Then $G(a)\ge l$. Indeed for side $x+y$ and degree $x$ the excess over $x^4$ is symmetric in $x,y$. If $x\ge y$, taking a complete $y$-block in the complement gives at least $y^4$ plus the excess for $(x-y,y)$. That excess is nonnegative by the constant singular value. On $Y$ subtract $a$ twice, $1-2a$ once, $3a-1$ once and $2-5a$ once, stopping at zero. On $X$ first subtract $a$, then apply the same construction at scale $a$ with ratio $1/a-1$. Similarly $G(z)\ge h(z)$ for $1/2\le z\le2/3$ on any compatible grid, using $z,1-z,2z-1$ successively. These constructions are lower bounds only.

## 2. A cut for every quotient

Delete $q-2$ heaviest whole unit squares with their lines. Reuse the [deletion and prefix proof](three-eighths.md#2-finding-a-cut-for-every-quotient), based on [Variable, pp. 2–3](earlier/Wanless-Variable.pdf#page=2) and [Peeling, pp. 3–5](earlier/Wanless-Peeling.pdf#page=3). Let $Z$ be the largest deleted hole mass so far, initially zero, $N$ the current side, $e=N-|A_{\rm rem}|$ and $f(Z)=2Z(1+Z)$. Put $C_0=a-l+\epsilon<C$, where $C=.346$ on $Y$ and $.44$ on $X$. Indeed $g$ is convex with endpoint derivatives $.28125,.544$, and $b$ is convex with $b'(5/7)=432/343$.

The cumulative loss beyond one per deletion is at most $f(Z)e$. As long as the side before deletion is at least $3+a$, the next hole mass $u$ satisfies

$$N-C_0-f(Z)e\le T_{\rm rem}\le(1-u)(N-e),\qquad u\le C_0/N<1/8.$$

The implication follows by $1-f(Z)>C_0/N$ and induction. The cap $K_{\rm rem}\le1-Z$ is inherited by restricting neighborhoods, which can be padded to unit size. At $N=2+a$ we have

$$
T_{\rm rem}\ge2+l-\epsilon-f(Z)e,\qquad
(1-Z-f(Z))e\le C_0-NZ,\qquad e\le C,
$$

since $N>3.25C$. In particular $Z\le (C-e)/(N-3.25e)$. Also $T_{\rm rem}\le 2+(a-e)^2$ since the squared singular values lie in $[0,1]$ with sum $N-e\in[2,3]$.

* On $Y$, $.898a-g(a)+\epsilon<.306$ by monotonicity, hence $Z\le C_0/(3+a)<.102$. With $z=\min(Z,.1)$ the cap still holds at $1-z$ and $f(Z)\le2.25z$. If $e\ge.33$ then $Z<.013$ and $g(3/8)-\epsilon-f(.013)C>(.4-.33)^2$, a contradiction. The two high Y comparisons now give $e<.03$.
* On $X$, $Z<.12$ and $f(Z)\le2.25Z$. If $e\ge.26$ then $Z<.1$ and $a-.44-.22e>(a-e)^2$. Check at $a=5/7$, $e=.26,.44$ by monotonicity in $a$ and concavity in $e$. Again this contradicts the two score bounds. The high X comparisons give $e<.02$.

Use the sharper cumulative cost $P(e)=2e^2+8e^3/3$ valid up to $.06$ in the cited prefix proof. Now $P(e)\le.063e$ on Y and $\le.042e$ on X. The low comparisons force a kernel entry above $.97$ or $.976$, respectively. Pad its neighborhoods and delete a heaviest unit. The new deficit is below $.06$ or $.044$ respectively. On side $1+a$, the three consecutive comparisons for the appropriate interval force $e<\eta$ since each chord dominates $P$. The deleted union and residual give a matched cut with crossing mass $e$ in each direction by regularity.

Put $m=q-1$. As in [the cut argument](three-eighths.md#3-moving-the-cut), minimize $e+\tau p$ over matched whole cuts of masses $m+p,1+v$, with $v=a-p$, $0\le p\le a$ and mean shorewise symmetric difference $H_0\le1/4$ from the initial cut. Now $e$ denotes the new crossing mass in one direction. We have $e+\tau p<\eta$ and $p\le H_0$ with $H_0(1-H_0)<2\eta-\tau p$. These give the following bounds.

| Range | $\eta$ | $\tau$ | $H_0<$ | $p<$ | $v>$ | $d\ge$ |
|---|---|---|---|---|---|---|
| Y | .00585 | .575 | .012 | .0075 | .3675 | 5 |
| X | .0015 | .20 | .0031 | .00251 | .7117 | 7 |

Write the blocks in reading order as $B,X_0,Y_0,D$. Let $\alpha,g_j$ be the row and column degrees in $X_0$, and $f_i,\beta$ those in $Y_0$. Let $A',B',F,H$ denote the maxima of $\alpha,\beta,f_i,g_j$. Single swaps and paired moves stay inside the radius since $H_0+1/d<1/4$. Optimality gives

$$A'+F\le1,\quad B'+H\le1,\quad F+H\le1+\tau,\quad A'+B'\le1-\tau\quad(p>0),$$

where only the last bound needs $p>0$.

## 3. Paying for movement on Y

We claim $G(v)\le G(a)-.005p$. Put $w=3/8$.

**Below the center.** For $v\le w$ the [fixed-side growth proof](three-eighths.md#1-normalization-and-the-child-problem) gives $G(v)\le g(w)-.04(w-v)$. To apply it even if $wd$ is nonintegral, suppose the latter threshold is met. In a degree-$v$ optimizer the heaviest $v$-square has holes $v^2u$, $u<1/8$, since $v^4+g(w)-.04(w-v)>(7/8)(1+v)v^3$. Delete it and its lines. The remaining unit has mass $v-v^2u$ in edges and trace at least $G(v)-2v^4u^2(1+u)$. Divide vertex masses by $w$ and split each vertex into eight identical twins of mass $1/(3d)$. This leaves the rescaled trace unchanged. The side is $8/3$, degrees are at most one and the deficit $(w-v)/w^2+(v/w)^2u$ is below $.18$. The [terminal inequality](thirds-terminal.md#terminal-inequality) yields

$$G(v)\le g(w)-.295w^2(w-v)+v^2u[2v^2u(1+u)-.295w^2]\le g(w)-.04(w-v).$$

Now $G(a)\ge g(w)+.28125(a-w)$ by convexity.

**Above the center.** If $w\le v\le a$, divide vertex masses of a degree-$v$ optimizer by $v$. Its side is $3+z$ with $z=1/v-2\in[1/2,2/3]$. Its score is at least $3+h(z)$ by the construction in section 1 on this grid. The tangent at $5/8$ gives $h(z)-(7z-3)/8\ge5/2048$. Thus a heaviest unit has holes $u<1/8$ by the kernel bound. After one deletion the side is $2+z$, deficit $u$, kernel cap $1-u$ and trace at least

$$2+h(z)-2u^2(1+u).$$

The `bridge` comparison excludes $u\in[.018,.125]$ by convexity of $2u^2(1+u)$. Return to the original grid. We have a $v$-square with hole mass $E<.018v^2$.

For $p>0$ use the [integral enlargement proof](around-three-eighths.md#2-a-uniform-comparison-on-the-original-grid) from [Five Sevenths, p. 8](Wanless-Five-Sevenths.pdf#page=8). Enlarge the square by $p$ on both shores. On its outside unit $D_0$, pack zeros with line capacities $p$ and weights $(D_0D_0^\top D_0)_{ij}+a^2$. The trimmed fractional packing with initial load $p/(1-v)$ per zero is bounded in weight by an integral packing. Since $v(1-a)-E>a^2$, one deletion per unmet pair suffices. The cited tangent calculation uses $T(D_0)\le2v^4+(v-2v^2)^2$, valid since $2\le1/v<3$. It gives

$$
\begin{aligned}
\frac{G(a)-G(v)}{4p}
&\ge \frac{v^2(1-2v)(3v-1)-(5v^2+a^2)E}{1-v}-(a+v)E\\
&\ge \frac{v^2}{1-v}\left[(1-2v)(3v-1)-.018(5v^2+a^2+(1-v)(a+v))\right].
\end{aligned}
$$

The bracket increases in $v$ and decreases in $a$. Its $v$ derivative is $5-12v-.018(8v+1-a)>0$. Taking $v=w,a=2/5$ gives a lower bound $.0062955$ for $(G(a)-G(v))/p$. This proves the claim, including the trivial case $p=0$.

## 4. A common score threshold on X

Let $Q_*$ be any degree-$v$ matrix on side $1+v$ with

$$T(Q_*)\ge v^4+G(a)-.4p-.8\eta. \tag{1}$$

Put $y=1/v-1\in[.375,.406]$. Since $b$ is a sum of fourth powers of affine functions with positive coefficients and $b'(.7117)>.4$,

$$T(Q_*)/v^4\ge 1+[b(v)-.0012]/v^4=2+g(y)-.0012(1+y)^4.$$

This uses $G(a)\ge b(a)$ only at $a$. Above $y=.4$ the expression $g(y)$ is just a polynomial. The `deep` comparison on side $2+y$ gives a kernel entry above $.963$ in rescaled units, hence a $v$-square with holes $E<.037v^2$ in original units.

We obtain $G(v)\le G(a)-.4p$. Otherwise $p>0$ and an optimizer at $v$ satisfies (1). Use the [enlargement with two deletions](eight-elevenths.md#2-locating-a-dense-square-and-paying-for-movement) of [Sharp, pp. 9–10](earlier/Wanless-Sharp.pdf#page=9). Here $v(1-a)-E>.174>.075>p+E/(1-a)$, as required for the short alternating path. With the same tangent estimate,

$$
\frac{G(a)-G(v)}{4p}\ge [v(2v-1)-E](1-E/(1-v))-(4v+p)E-2a^2E/(1-v)>.128.
$$

Use $.7117$ as the lower bound for $v$, and $8/11,.037(8/11)^2$ as upper bounds for $a,E$. This contradicts the assumed failure.

## 5. Paying for repair on X

Set $Q=J-D$, with row and column degrees $v+f_i,v+g_j$ and $U_Q=\int_Q f_i g_j$. We need

$$
\frac{T(Q)-v^4-G(a)+.4p}{4}\le (2v^2-.20)e+2e^2+U_Q. \tag{2}
$$

Here is the adaptation of [the marked repair](eight-elevenths.md#3-repair-relative-to-the-upper-bound) from [Five Sevenths, pp. 9–13](Wanless-Five-Sevenths.pdf#page=9). If $e=0$ apply section 4. Otherwise $\lambda^2\le e<.0015$ so $\lambda<.039$.

Charge $2v^2+2b_0$ per unit removed at current excess $b_0$. The $2b_0$ terms integrate to at most $2e^2$. Delete direct edges between excessive lines, saving $.20$ per unit after charging their excess products to $U_Q$, since $3v^2/4>.20$. The remaining excessive rows and columns span an empty rectangle. For an excessive pair $i,j$ use neutral intermediates $k\in N(j),\ell\in N(i)$ with $k\ell$ absent. Delete $i\ell,kj$, insert $k\ell$. The deletions cost at most the budget and the insertion kernel counts as savings by convexity on the initial tangent of the edit. All insertions persist since intermediates lie outside the fixed surviving excessive sets.

First choose such edits anywhere with both prior inserted line loads below $.009$. These restricted edits have load at most $L=\max(.018,\lambda)$ on each line. At exhaustion freeze the heavy lines, with loads at least $.009$. They have mass at most $1/6$ per shore. For every remaining excessive pair, the light part of $N(j)\times N(i)$ is full and stays full. For unrestricted edits choose a light $k$ and a missed $\ell$ as in the cited argument. Then $|N(i)\cup N(k)|\le v+1/6$, and the union of deletion rectangles, after allowing for their intersection in the insertion rectangle, costs at most $v(v+1/6)+b_0$ per unit. Each unrestricted edit saves at least $v(v-1/6)>.38$ per unit. Let their total mass be $h_u$.

For the repaired matrix $Q_*$ put

$$\delta=(v^4+G(a)-.4p-T(Q_*))/4\ge0.$$

If $\delta\ge.20e$ we are done. Otherwise (1) holds. In units rescaled by $v$ take the resulting unit with holes below $.037$. Minimize $\theta+.10s$ on nearby whole matched cuts of side masses $1+s,1+r_0$, $s+r_0=y$, both offsets nonnegative, with crossing mass $\theta$ in each direction. Use the same radius $1/4$. As in [the inner cut proof](eight-elevenths.md#4-the-cut-inside-the-repaired-graph), the mean change $H_1$ satisfies $H_1(1-H_1)\le.074-.10s$, so $H_1<.081$, $s<.073$, $r_0>.302$. The moves are available since $.081+.039/.7117<1/4$.

**Two estimates on this cut.** Use the local notation of section 2, with penalty $.10$, and put $A_{r_0}(z)=z-r_0(z-r_0)_+/2$, $W=1-r_0/2$. Repairing both diagonals together gives a feasible competitor bounded by $v^4+G(a)-.4p$ in original units by section 4. Thus [equation (4) at eight elevenths](eight-elevenths.md#4-the-cut-inside-the-repaired-graph) gives

$$
\begin{aligned}
\delta/v^4&\ge(2-y-s^2-r_0^2)\theta-4\theta^2-\mathcal R_c,\\
\mathcal R_c&=\int_{X_0}[A_{r_0}(\alpha)+Wg_j]+\int_{Y_0}[A_{r_0}(\beta)+Wf_i].
\end{aligned} \tag{3}
$$

Take $\gamma=1.04$ and then $\gamma=.90+2sr_0$. Use the cap $M(s)=.8125+.5s\le.849$. Indeed $W\le M(s)$, $1.10M(s)\le.90+2sr_0$, and $A_{r_0}(.90)\le A_{.302}(.90)<.8125$ since $r_0\le.406$. The mixed sum $A_{r_0}(z)+W(1-z)\le1-r_0(1-r_0)/2<.90$.

For $s>0$ the two orientation maxima are at most $M(s)$ by $A'+B'\le.90$, and sum to at most $\gamma$ by the mixed and move bounds. Raise the caps to sum $\gamma$. Pairing charges in $[0,M]$ via $x+z\le M+xz/M$ and extending products to all pairs gives a quadratic cost at most $[1+M(s)/(\gamma-M(s))]\theta^2$ beyond $\gamma\theta$. For $s=0$ the cited unit-hole pairing gives $[1/\gamma+1+.8125/(\gamma-.8125)]\theta^2$. In the second pass keep $\gamma-M(s)\ge.0875$ since $2r_0>.5$. Including $4\theta^2$ the respective costs are at most $9.6\theta^2$ and $15.4\theta^2$. As $2-y-y^2>1.429$, we obtain

$$\delta/v^4\ge(.389-9.6\theta)\theta,\qquad
\delta/v^4\ge(.529-15.4\theta)\theta.$$

At $.0034$ and $.037$ the first right side exceeds $.20\eta/.7117^4$. Since $\theta\le.037$, concavity forces $\theta<.0034$. Thus $\delta/v^4\ge.476\theta$.

**Which insertions survive across the cut?** In original units let $B_{\rm off}=2v^2\theta$, let $D_1$ be the off-block mass of restricted insertions and put $R=B_{\rm off}-D_1$. We claim

$$\delta\ge .20D_1+2vLR. \tag{4}$$

For $\theta=0$ this is immediate. Otherwise there are two cases.

* If $\lambda\le.018$, mark those insertions and put $z_1=D_1/v^2$. As in the [marked estimate](eight-elevenths.md#5-paying-for-the-surviving-insertions), the marked line loads are at most $.018/v$. In (3) their charges are at most $2(1+.849)(.018/v)\theta$. Pairing the other charges at $.90$ costs at most $.90(2\theta-z_1)+2\theta^2$. Hence $\delta/v^4\ge.90z_1-.485\theta$. With $x=z_1/\theta\in[0,2]$,

$$.7117^2\max(.476,.90x-.485)\ge .20x+.027(2-x).$$

Check $0,961/900,2$. This proves (4) since $2vL<.027$.

* If $\lambda>.018$, each normalized crossing degree on a given orientation is at most $\theta/(\lambda/v)$ by the mass of a single vertex. Directly in (3),

$$\delta/v^4\ge[1.429-4(.0034)-2(1+.849)(8/11)(.0034)/.018]\theta>.90\theta.$$

This pays $.20B_{\rm off}$ since $.90(.7117)^2>.40$, and $2vL<.057$.

For the remaining restricted insertions $U$ inside the blocks, use the [within-block intersection count](eight-elevenths.md#5-paying-for-the-surviving-insertions). Both block sizes are at most one in original units. Their current off-block mass never exceeds $B_{\rm off}+2e<.007$. On each participating line its current off-block degree is at most $L$ plus its final unmarked off-block degree plus its unrestricted load. Indeed earlier restricted insertions and remaining restricted deletions (including the deletion in the current edit) there together use at most that line's total restricted load. The savings are at least

$$[v(2v-1)-2vL-.007]|U|-2vL(R+h_u).$$

The bracket exceeds $.237$. Adding (4) and the unrestricted savings pays at least $.20$ per unit, since $.38-.057>.20$. Together with direct deletions this proves (2).

## 6. The outer blocks and equality

Use the outer notation of section 2. Put $A_0(z)=[z-v(z-v)_+]/2$ and $w(z)=(1-v/2)z\le Wz$. All constants in the next two tables have [rational checks](../intervals/paired-transfer/scalars.py).

| Range | Growth $\sigma$ | $L_0$ | $J_0$ | $W$ | $M_0$ | $P_0$ | $c_B$ | $S_0$ |
|---|---|---|---|---|---|---|---|---|
| Y | .005 | .44 | 2.5 | .817 | .4 | 1.29 | 3.51 | .0206 |
| X | .4 | −.057 | 3.5 | .645 | .401 | 1.046 | 4.45 | .00668 |

For Y apply [ordinary repair](three-eighths.md#4-repair-and-grouping) and section 3. For X insert (2) in [the complement and crossing calculation](eight-elevenths.md#6-the-outer-diagonal-and-strictness), which cancels $U_Q$. Here $L_0\le1-a-a^2$ on Y and $L_0\le1-a-a^2+.20$ on X. This gives

$$
\frac{T(A)-T(B)-1-G(a)+\sigma p}{4}
\le -L_0e+J_0e^2+\int_{X_0}[A_0(\alpha)+w(g_j)]+\int_{Y_0}[A_0(\beta)+w(f_i)].
$$

We have $A_0(z)\le\min(M_0,z/2)$. Pair at caps $\max(M_0,WH),\max(M_0,WF)$, whose sum is at most $P_0$ by the move bounds. Extending products to all pairs costs at most $We^2/M_0$. Consequently

$$
\begin{aligned}
C_B=m+p-T(B)&\le (1-\sigma)p+4[P_0-L_0+(J_0+W/M_0)e]e+\Delta\\
&\le (1-\sigma)p+c_B e+\epsilon<S_0
\end{aligned}
$$

since $c_B\tau\ge1-\sigma$ and $e+\tau p<\eta$. The grouping and diagonal bounds of [Bands, pp. 7–9](earlier/Wanless-Bands.pdf#page=7) using [Third, pp. 17–18](Wanless-Third.pdf#page=17) apply as [at the center](three-eighths.md#4-repair-and-grouping). Indeed $d\ge5$, $p,C_B<.033$, $5.5(C_B-e)+e<1$ and $.13(k+p)-C_B+.87e>0$ for $k\ge2$. Write $I$ for the mass between unlike labels inside $B$ after grouping into $m$ labels, $I=0$ if $m=1$, and $S=I+e\le C_B$.

Using exactly the endpoint charges $\mathcal R$ and diagonal estimate in [sections 4–5 at the center](three-eighths.md#5-paying-for-crossings) yields

$$
\Delta/4\ge(\sigma/4-p^2/4)p+(1+L_0)e+I-\mathcal R
-1.10(p+S)S-.5I^2-J_0e^2. \tag{5}
$$

We verify $\mathcal R\le\gamma e+\rho I+D_0eS+H_2S^2$ with the following values.

| Range | $\gamma$ | $\rho$ | $\xi$ | Positive offset cap $M_1$ | $D_0$ | $H_2$ |
|---|---|---|---|---|---|---|
| Y | 1.29 | .785 | .26 | .817 | 2.78 | 5.90 |
| X | .912 | .895 | .009 | .78 | 3.42 | 9.22 |

Cap the internal charges at $\rho$ and pay the excess by raising the exterior function to

$$A_*(z)=z-v(z-v)_+/2+(z/2+.5-\rho)_+(1-z)/z,\quad A_*(0)=0.$$

Put $u=\max(\xi,WF),u'=\max(\xi,WH)$. We need $A_*(z)\le z$, $A_*(z)+\max(\xi,W(1-z))\le\gamma$ and $u+u'\le\gamma$.

* On Y the shift is at most $\rho-\sqrt{.57}<.3675(.57-.4)/2$ and active only above $.57$. The mixed bound follows from $1+\xi<\gamma$.
* On X the shift is at most $\rho-\sqrt{.79}<.0062<v(.79-v)/2$. Use the increasing envelope replacing $v$ by $8/11$ in $A_*$ since $2v>1$. With $\xi$ the maximum is at one. With $W(1-z)$ the unshifted maximum occurs at $8/11$, and $8/11+W(1-8/11)+.0062<\gamma$.
* In both cases use $F+H\le1+\tau$ for the last bound, including the floors.

For $p>0$, $A'+B'\le1-\tau$ implies each orientation cap is at most $M_1$ (on X evaluate the shifted envelope at $.80$). The sum of the two caps is at most $\gamma$ by the mixed and move bounds. The [positive offset estimate](three-eighths.md#5-paying-for-crossings) costs at most

$$W[1/(\gamma-M_1)+1/M_1]e^2+S^2/\rho\le H_2 S^2$$

beyond $\gamma e+\rho I$. For $p=0$ put $c=\gamma-u-u'$, $r_1=\min(\rho,\gamma-u)$, $r_2=\min(\rho,\gamma-u')$. Then $0\le c\le\gamma-2\xi\le\rho$ and $c\le r_i$. The same zero-offset argument applies since $1/(1-S/(1-2S))<1.04$. Write $j=\gamma-W$, $k=\min(W,\rho)$. If either $r_i$ clips at $\rho$, the other is at least $j$. Otherwise both are at least $j$ and their sum is at least $\gamma$. Hence $r_1r_2\ge jk$ and $1/r_1+1/r_2\le1/j+1/k$. The extra cost is at most

$$W(1/j+1/k)eS+[2.17\rho+2(1.04)+\rho/(jk)]S^2\le D_0eS+H_2S^2.$$

In (5) charge $1.10pS$ against $e+I$ on Y using $p<.0075$, and against $p$ on X using $S<.00668$. This gives

$$
\begin{aligned}
Y:\quad \Delta/4&\ge.001p+.141e+.206I-7S^2-2.78eS-.5I^2-2.5e^2\ge .001p+.003S,\\
X:\quad \Delta/4&\ge.092p+.031e+.105I-10.32S^2-3.42eS-.5I^2-3.5e^2\ge .092p+.005S.
\end{aligned}
$$

For the last inequalities put $I=S-e$. After subtraction the remainders are concave in each variable separately and along $S=e$. Check $(e,S)=(0,0),(0,S_0),(\eta,\eta),(\eta,S_0)$. The smallest positive margins are $.0003016747$ and $.00000021$ respectively.

For a maximizer $\Delta\le0$, hence $p=e=I=0$. The $m$ labels require mass at least one per shore and have total mass $m$. They are complete components. The residual must optimize, and conversely every maximizing residual attains equality. This proves the theorem and hence the two-step formula.

If there are $k<q$ connected components, contracting the $m$ labels and the residual requires at least $q-k$ crossing edges. Thus $2e+I\ge(q-k)/d^2$. Including the case $\Delta>\epsilon$ gives a loss of at least

$$\min\{2.5\cdot10^{-10}d^4,\ c(q-k)d^2\}$$

four-cycles, with $c=.0015$ on Y and $.0025$ on X. The [common-neighbor argument](component-deficit.md#the-loss-at-a-prescribed-component-count) gives a second estimate and removes this truncation, with a smaller absolute constant. Full disconnection outside the ranges proved here remains a separate problem.

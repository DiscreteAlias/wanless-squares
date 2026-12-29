# Eight elevenths from three eighths

[Exact certificates](../intervals/eight-elevenths/) · [Three eighths](three-eighths.md) · [Scope of the interval results](intervals.md)

**Theorem for review.** Let $q\ge2$ and $t\ge1$ be integers. At side $n=(11q+8)t$ and degree $d=11t$, the maximum over regular binary matrices is

$$\max_A\operatorname{tr}((AA^\top)^2)=(14641q+4276)t^4.$$

There is one maximizing class up to independent row and column permutations. Take $q-1$ complete blocks of side $11t$ and the bipartite complement of the [three-eighths maximizer](three-eighths.md) at side $19t$ and degree $8t$. Thus every maximizer is disconnected. Subtracting $nd(2d-1)$ from the trace and dividing by four gives the maximum number of unoriented four-cycles. At $q=2,t=1$ it is 6,657.

The key is to measure the repair loss against an upper bound for the smaller optimum. We can then locate a dense square in the repaired matrix without knowing the optimum for any neighboring ratio. This is a computer-assisted argument subject to review. All finite inequalities have exact checks. The graph deductions are mathematical arguments outside the degree-six formalization.

## 1. The outer cut

Use the weighted conventions of [three eighths, sections 1–3](three-eighths.md). Each vertex has mass $\lambda=1/d$, the degree is one, $T$ is the fourth trace in these units and $K=AA^\top A$. Put

$$a=8/11,\qquad g=4276/14641,\qquad m=q-1,\qquad \eta=.0015.$$

Write $G(v)$ for the largest trace at degree $v$ and side $1+v$ on this grid, less $v^4$. By complementation, $1+G(v)$ is the optimum at degree one on that side. At $v=a$ the smaller problem has quotient two and remainder ratio $3/8$, so

$$G(a)=a^4(2093/1024-1)=g.$$

The displayed construction has normalized score $q+g$. Suppose $\Delta=q+g-T(A)\le10^{-9}$, allowing negative $\Delta$.

**Localization.** Use the [analytic deletion bounds and prefix estimate](three-eighths.md#2-finding-a-cut-for-every-quotient) and the [six outer comparisons](../intervals/eight-elevenths/). After $q-2$ heaviest unit deletions, write $N=2+a$, $e=N-|A_{\rm rem}|$ and $Z$ for the largest hole mass deleted, or zero for an empty prefix. With $C=.436>a-g+10^{-9}$ and $f(Z)=2Z(1+Z)$, the same induction gives

$$
\begin{aligned}
Z&\le C/(3+a)<.12,\qquad K_{\rm rem}\le1-Z,\\
T_{\rm rem}&\ge 2+g-10^{-9}-f(Z)e,\qquad
(1-Z-f(Z))e\le C-NZ .
\end{aligned}
$$

Indeed, before each deletion the side is at least $3+a$, so $1-f(Z)>C/(3+a)$ suffices for the induction. At the terminal side $N>(3+2Z)C$ implies $e\le C$.

If $e\ge.26$ then $Z\le(C-e)/(N-3.25e)<.1$, using monotonicity in $e$. The squared singular values lie in $[0,1]$ and sum to $N-e$, giving $T_{\rm rem}\le2+(a-e)^2$ by convexity. But $g-10^{-9}-.22e>(a-e)^2$ at both $.26$ and $.436$, hence throughout by concavity. This is impossible since $f(Z)\le.22$. The **large** and **larger** comparisons exclude $[.02,.26]$ since $f(Z)\le2.25Z$.

Now use the sharper prefix cost $P(e)=2e^2+8e^3/3\le.042e$. The **dense** comparison forces some kernel entry above $.976$. Its neighborhoods, padded to units, contain a square with fewer than $.024$ holes. Deleting a heaviest unit gives side $1+a$ and new deficit $e<.044$. The sharper prefix estimate still holds. On $[.0015,.002]$, $[.002,.006]$ and $[.006,.046]$, $P(e)/e$ is bounded by $.0041,.0122,.1$ respectively. The **bottom**, **medium** and **upper** comparisons force $e<\eta$.

**Allow movement.** The deleted union and remainder give a matched cut with crossing mass $e$ in each direction. Minimize $e+.20p$ over whole matched cuts of masses $m+p,1+v$ with $p+v=a$, $p,v\ge0$, within mean shorewise symmetric difference $h\le1/4$ of this cut. Reuse $e$ for the new crossing mass. As in the [cut argument](three-eighths.md#3-moving-the-cut),

$$e+.20p<\eta,\qquad h(1-h)<2\eta-.20p.$$

Thus $h<.0031$, and $p\le h$ gives $p(1.20-.0031)<2\eta$, so $p<.00251$ and $v>.7247$. All required single moves stay inside the radius since $d\ge11$. Write the blocks in reading order as $B,X,Y,D$. The row and column degrees of $X$ are $\alpha,g_j$, those of $Y$ are $f_i,\beta$. Denote the maxima of $\alpha,\beta,f_i,g_j$ by $A',B',F,H$. Optimality gives

$$A'+F\le1,\quad B'+H\le1,\quad F+H\le1.20,\quad A'+B'\le.80\quad(p>0),$$

where only the last inequality needs $p>0$.

## 2. Locating a dense square and paying for movement

Consider any degree-$v$ graph $Q_*$ of side $1+v$ with

$$T(Q_*)\ge v^4+g-.4p-.8\eta. \tag{1}$$

Divide vertex masses by $v$. The new side is $2+y$ with $y=1/v-1\in[3/8,.38]$. The normalized score satisfies

$$T(Q_*)/v^4\ge 1+(g-.4a-.8\eta)(1+y)^4+.4(1+y)^3
>2093/1024-.0044+1.5(y-3/8).$$

The second inequality holds at $3/8$ and the derivative of the middle expression exceeds $1.5$ throughout. For its negative term use $1+y\le1.38$ and for its positive term use $1+y\ge11/8$. By the **deep** comparison a kernel entry exceeds $.963$, giving a whole $v$-square with holes $E<.037v^2$ in original units.

We obtain the growth bound

$$G(v)\le g-.4p. \tag{2}$$

At $p=0$ it is equality. Otherwise, if (2) fails, an optimizer satisfies (1). Enlarge the dense square by $p$ on both shores, filling its new strips and corner. This gains at least $a^4-v^4-4(2vp+p^2)E$ in trace by counting the new rectangles spoiled by an old hole. On the remaining unit the row and column degrees start at $v-f_i^0,v-g_j^0$ with both shortages integrating to $E$. Increase all degrees there by $p$ using the [integral filling argument of Sharp, pp. 9–10](earlier/Wanless-Sharp.pdf#page=9).

In detail, put weight $p/(1-v)$ on the zeros and trim first rows then columns to load at most $p$. Integral bipartite flow leaves unmet mass at most $pE/(1-v)$. Each unmet pair can be corrected with at most two deletions by the alternating path argument there, since $v(1-a)-E>.178$ and $p+E/(1-a)<.075$. On the fixed tangent of $T/4$ just before this filling, the kernel on the unit is between $v(2v-1)-E-v(f_i^0+g_j^0)$ and $a^2$. Count the packing, ignore subsequent additions and charge all deletions, including any packed edges removed. Convexity gives

$$\frac{g-G(v)}{4p}\ge
[v(2v-1)-E](1-E/(1-v))-(4v+p)E-2a^2E/(1-v)>.151,$$

using $.7247$ below and $a,.037a^2$ above for $v,E$ as appropriate. This contradicts failure of (2). The proof uses the exact value at $a$ and no classification at $v<a$.

## 3. Repair relative to the upper bound

Put $Q=J-D$, where $J$ is all ones. Its degrees are $v+f_i,v+g_j$ with each excess integral $e$. Write $U_Q=\int_Q f_i g_j$. We will prove

$$\frac{T(Q)-v^4-g+.4p}{4}\le (2v^2-.20)e+2e^2+U_Q. \tag{3}$$

We adapt the [marked repair of Five Sevenths, pp. 9–13](Wanless-Five-Sevenths.pdf#page=9). The constants and the comparison for the repaired graph change. For $e=0$ use (2). Otherwise $\lambda^2\le e$ and $\lambda<.039$.

**Charges for edits.** At current excess mass $b$, charge $2v^2+2b$ per unit removed. On the initial tangent of each whole edit, the kernel at an edge with excesses $x,z$ is at most $v^2+b+v\min(x,z)$ by summing degrees on the smaller neighborhood. Delete direct edges between excessive endpoints first. Each saves at least $.20$ per unit after allowing an extra charge $xz$, since $v\min(x,z)-xz\le v^2/4$ and $3v^2/4>.20$. These products integrate to at most $U_Q$ on distinct original edges. Convexity makes tangent losses upper bounds on actual losses of $T/4$. Summing the $2b$ terms over steps of mass $\lambda^2$ costs $e^2+e\lambda^2\le2e^2$.

Fix the surviving excessive rows and columns after all direct deletions. They span an empty rectangle. For excessive $i,j$, take $k\in N(j)$ and $\ell\in N(i)$ with $k\ell$ absent. The intermediates are neutral, so such $\ell$ exists by degree comparison. Delete $i\ell,kj$ and insert $k\ell$. Both intermediates stay neutral. The fixed rectangle remains empty by induction, so intermediates always lie outside its two sets, insertions persist and excessive neighborhoods only shrink. The two deletions cost at most $2v^2+2b$ per unit and the kernel at the insertion is a saving.

Use such a step whenever **any** excessive pair admits intermediates both with prior inserted line load below $.010$. Call these steps restricted. Each line has total restricted load at most $L=\max(.020,\lambda)$, since for $\lambda\ge.010$ no second use is possible. At exhaustion freeze the heavy lines of load at least $.010$, of mass at most $.15$ on each shore.

For every remaining excessive pair the light part of $N(j)\times N(i)$ is full and stays full. Choose a light $k\in N(j)$ and a missed $\ell\in N(i)$. Then $|N(i)\cup N(k)|\le v+.15$. The two deletion rectangles intersect only inside the insertion rectangle, so the net tangent loss is at most the edge mass in $(N(\ell)\cup N(j))\times(N(i)\cup N(k))$, bounded by $v(v+.15)+b$. Thus each unrestricted step saves at least $v(v-.15)>.40$ per unit. Write $h_u$ for their total mass.

**Measure the final shortfall.** With $Q_*$ the resulting regular graph, put

$$\delta=(v^4+g-.4p-T(Q_*))/4\ge0$$

by (2). If $\delta\ge.20e$, this pays for all required savings. Otherwise (1) holds, so there is a unit with fewer than $.037$ holes after dividing the vertex masses by $v$. We use this same $\delta$ both to locate the unit and to pay for insertions that cross the cut below.

## 4. The cut inside the repaired graph

Minimize $\theta+.10s$ on nearby whole matched cuts of normalized masses $1+s,1+r$ with $s+r=y$, $s,r\ge0$. Here $\theta$ is the crossing mass in each direction, and the radius about the unit cut is $1/4$. As before the mean change $H_0$ satisfies

$$H_0(1-H_0)\le \theta+.037\le .074-.10s.$$

Thus $H_0<.081$, $s(1.10-s)\le.074$, $s<.073$ and $r>.302$. Single moves are allowed since $.081+.039/.7247<1/4$. Use the degree notation of section 1 locally on this cut. The two swap bounds still hold, $F+H\le1.10$, and $A'+B'\le.90$ if $s>0$.

Repair the two diagonals separately to degree one. Together they give a feasible competitor for the degree-$v$ optimum in original units and hence score at most $v^4+g-.4p$ by (2). The complement and crossing estimates [(2), (3) and (5) of Five Sevenths](Wanless-Five-Sevenths.pdf#page=9) therefore give

$$
\begin{aligned}
\delta/v^4&\ge(2-y-s^2-r^2)\theta-4\theta^2-\mathcal R_c,\\
\mathcal R_c&=\int_X[A_r(\alpha)+Wg_j]+\int_Y[A_r(\beta)+Wf_i],\\
A_r(z)&=z-r(z-r)_+/2,\qquad W=1-r/2\le.849.
\end{aligned} \tag{4}
$$

Here $X,Y$ refer to the inner cut only. In combining the two repair estimates the coefficient $1-s/2$ was increased to one. Also $A_r(z)+W(1-z)\le1-r(1-r)/2<.90$.

**Two passes.** Use $\gamma=1.04$, then $\gamma=.90+2sr$. We have $1.10W\le\gamma$ for both since $1.10W\le.89375+.55s\le.90+2sr$. When $s>0$, cap the two orientations at $\max(A_r(A'),WH)$ and $\max(A_r(B'),WF)$. Each is at most $.849$ since $A_r(.90)<.849$. Their sum is at most $\gamma$ by the mixed and move bounds. Raise the caps to sum $\gamma$ within $[\gamma-.849,.849]$. On each crossing use $x+z\le M+xz/M$ for charges in $[0,M]$. Extending products to all pairs and maximizing the sum of reciprocals at an endpoint gives

$$\mathcal R_c\le\gamma\theta+[1+.849/(\gamma-.849)]\theta^2.$$

When $s=0$, $W\le.8125$. Use the [unit-hole pairing on p. 12](Wanless-Five-Sevenths.pdf#page=12) with $u_1=WF,u_2=WH$, $A=\gamma-u_1$, $B=\gamma-u_2$, $c=\gamma-u_1-u_2$. For $J_1,J_2$ the integrals of $\min(1,\alpha/A),\min(1,\beta/B)$, respectively, pairing on the holes of the unit gives

$$
\begin{aligned}
\mathcal R_c&\le\gamma\theta+cJ_1J_2+W\theta(J_1+J_2)\\
&\le\gamma\theta+[1/\gamma+1+.8125/(\gamma-.8125)]\theta^2.
\end{aligned}
$$

Here $AB=\gamma c+u_1u_2$, $A+B\ge\gamma$, and $A,B\ge\gamma-.8125$. Including $4\theta^2$, the quadratic coefficients are at most $9.6$ and $22$ on the two passes. Using $s^2+r^2=y^2-2sr$, we get

$$\delta/v^4\ge(.435-9.6\theta)\theta,\qquad
\delta/v^4\ge(.5756-22\theta)\theta.$$

At $.00275$ and $.037$ the first expression exceeds $.20\eta/.7247^4$. Since $\theta\le.037$, concavity forces $\theta<.00275$. The second estimate gives $\delta\ge.515v^4\theta$.

## 5. Paying for the surviving insertions

Return to original units. Both blocks have side at most $v(1+y)=1$. Let $B_{\rm off}=2v^2\theta$ be the final off-block edge mass, $D_1$ the restricted insertion mass off block and $R=B_{\rm off}-D_1\ge0$. We claim

$$\delta\ge .20D_1+.041R. \tag{5}$$

If $\theta=0$ this holds immediately. Otherwise $\theta\ge\lambda^2/v^2$, so $\delta\ge.515v^2\lambda^2>.20\lambda^2$. From $\delta<.20e$ and integrality we obtain $e\ge2\lambda^2$, hence $L\le.028$.

Mark the edges of $D_1$ and put $z_1=D_1/v^2$. In (4) each line has marked degree at most $.028/v$. The marked part of $\mathcal R_c$ is at most $2(1+.849)(.028/v)\theta$, by integrating each endpoint charge over its incident marked edges. Each unmarked charge is at most $.90$ because $A_r(1)<.90$. Pairing at $.90$ and extending products to all pairs costs at most $.90(2\theta-z_1)+2\theta^2$. Thus

$$\delta/v^4\ge .90z_1-.485\theta,$$

since $1.8-1.4756+6(.00275)+2(1+.849)(.028/.7247)<.485$. Combining with the second pass proves (5). Indeed, for $x=z_1/\theta\in[0,2]$ we have

$$ .7247^2\max(.515,.90x-.485)\ge.20x+.041(2-x)$$

by checking the endpoints and the intersection $10/9$.

**Insertions within a block.** Let $U$ denote these restricted additions. For $k\ell\in U$, let $c_k,c'_\ell$ be the current off-block degrees at insertion. As in [Five Sevenths, p. 13](Wanless-Five-Sevenths.pdf#page=13),

$$K_{k\ell}\ge v(2v-1)-v(c_k+c'_\ell)-(B_{\rm off}+2e).$$

Indeed intersect the neighborhood of $k$ with each own-block neighbor's neighborhood at $\ell$ inside a block of size at most one. There are $v-c'_\ell$ such neighbors in mass. Their total off-block degree is at most the current off-block mass, at most $B_{\rm off}+2e$ since at most $2e$ of deletions remain.

A line used here remains neutral thereafter. Its earlier surviving restricted additions and its later restricted deletions together consume at most its total restricted load. Thus $c_k\le L+R_k+h_k$ with $R_k$ the final off-block degree outside the marks and $h_k$ the unrestricted line load. The column bound is identical. Since $B_{\rm off}+2e<.006$ and the line load of $U$ is at most $L$, integration gives savings at least

$$[v(2v-1)-2vL-.006]|U|-2vL(R+h_u).$$

When $\theta>0$ this exceeds or equals $.20|U|-.041(R+h_u)$ by $L\le.028$. When $\theta=0$ use $R=0,L\le.039$ to get at least $.20|U|-.057h_u$. Adding (5), the unrestricted savings $.40h_u$ and the direct savings pays $.20e$ in either case. This proves (3).

## 6. The outer diagonal and strictness

Return to section 1's cut. We give the constants for the [grouping and crossing calculation](three-eighths.md#4-repair-and-grouping) so the dependence on the stronger repair is explicit. Set

$$A_0(z)=[z-v(z-v)_+]/2,\qquad w(z)=(1-v/2)z\le Wz,\quad W=.638.$$

Insert (3) into the [complement identity and crossing bound, p. 9](Wanless-Five-Sevenths.pdf#page=9). The product $U_Q$ cancels and $1-v-v^2+.20\ge-.057$, giving

$$
\begin{aligned}
\frac{T(A)-T(B)-1-g+.4p}{4}\le{}&.057e+3.5e^2\\
 &+\int_X[A_0(\alpha)+w(g_j)]+\int_Y[A_0(\beta)+w(f_i)].
\end{aligned} \tag{6}
$$

Use $A_0(z)\le\min(.401,z/2)$. The caps $\max(.401,WH),\max(.401,WF)$ sum to at most $1.04$ by the move bounds. Pairing charges and bounding products on all pairs gives

$$
\begin{aligned}
C_B=m+p-T(B)&\le.6p+4[1.04+.057+(3.5+W/.401)e]e+\Delta\\
&\le.6p+4.42e+10^{-9}<.00664,
\end{aligned}
$$

since $e+.20p<.0015$. The [analytic grouping and diagonal estimates of Bands, pp. 7–9](earlier/Wanless-Bands.pdf#page=7) apply as in three eighths. In particular $d\ge11$, $p,C_B<.033$, $5.5(C_B-e)+e<1$ and $.13(k+p)-C_B+.87e>0$ for $k\ge2$.

Use the resulting $m$ labels, internal crossing mass $I$, $S=e+I\le C_B$ and charges $\mathcal R$ of [three eighths, sections 4–5](three-eighths.md#5-paying-for-crossings). For $m=1$ take $I=0$. Adding the diagonal estimate to (6) gives

$$
\Delta/4\ge(.10-p^2/4-1.10S)p+.943e+I-\mathcal R-1.10S^2-.5I^2-3.5e^2. \tag{7}
$$

**Charge bounds.** Take $\gamma=.912$, $\rho=.895$, $\xi=.009$. Cap the internal charges at $\rho$ and pay the excess by raising the exterior function to

$$A_*(z)=z-v(z-v)_+/2+(z/2+.5-\rho)_+(1-z)/z,\qquad A_*(0)=0.$$

The shift above $.79$ is at most $\rho-\sqrt{.79}<.0062<v(.79-v)/2$, so $A_*(z)\le z$. For the increasing upper envelope replace $v$ by $a$ since $2v>1$. On the shifted part its derivative is $(1-a)/2+(\rho-.5)/z^2>0$. With the floor $\xi$ the envelope is bounded by $1-a(1-a)/2+\xi<\gamma$. Before adding the shift the mixed envelope with $W(1-z)$ peaks at $a$ since $W\ge1-a/2$. Therefore

$$A_*(z)+\max(\xi,W(1-z))\le \gamma$$

using $a+W(1-a)+.0062<\gamma$. Also $A_*(.80)<.78$ using the actual shift there.

* For $p>0$ both exterior caps are at most $.78$ because $A'+B'\le.80$. The maxima of the two charges on each orientation sum across orientations to at most $\gamma$ by the mixed and move bounds. As in the positive offset calculation the combined cost beyond $\gamma e+\rho I$ is at most $W(1/.132+1/.78)e^2+S^2/\rho$.
* For $p=0$ put $u=\max(\xi,WF)$, $u'=\max(\xi,WH)$. Then $0\le c=\gamma-u-u'\le.894<\rho$. With $r_1=\min(\rho,\gamma-u)$ and $r_2=\min(\rho,\gamma-u')$ we have $c\le r_i$, $r_i\ge.274$ and $r_1+r_2\ge\gamma$. Indeed if either minimum clips at $\rho$ the sum is at least $.895+.274$. The [zero offset calculation](three-eighths.md#5-paying-for-crossings) now bounds the extra cost by

$$W(1/.274+1/.638)eS + [2.17\rho+2(1.04)+\rho/(.274\cdot.638)]S^2.$$

Here $1/r_1+1/r_2\le1/.274+1/.638$ and $r_1r_2\ge.274\cdot.638$ by minimizing the sum to $\gamma$ and checking the endpoints. The label imbalance estimate still holds since $1/(1-2S)<1.04$.

Both bounds give $\mathcal R\le.912e+.895I+3.34eS+9.16S^2$. In (7) the coefficient of $p$ exceeds $.092$. Consequently

$$
\begin{aligned}
\Delta/4&\ge.092p+.031e+.105I-10.26S^2-3.34eS-.5I^2-3.5e^2\\
&\ge.092p+.005S.
\end{aligned}
$$

To check the last line subtract $.005S$ and use $I=S-e$. The quadratic is concave in each variable separately and on $S=e$. The four required points are $(0,0),(0,.00664),(.0015,.0015),(.0015,.00664)$ in $(e,S)$. The smallest positive margin is $21/40000000$. See the [rational checks](../intervals/eight-elevenths/scalars.py).

A maximizer has $\Delta\le0$, forcing $p=e=I=0$. Each label needs at least unit mass per shore by regularity, and their total is $m$, so each is complete. The residual is connected since its side is below two. Its complement must maximize at three eighths, which proves the stated classification in both directions.

For a connected graph there must be at least $m$ edges between the $m+1$ groups, hence $I+2e\ge m/d^2$. Accounting also for $\Delta>10^{-9}$ gives

$$C_4^{\max}-C_4(A)\ge\min\{2.5\cdot10^{-10}d^4,\ .0025(q-1)d^2\}.$$

This proves the comparison at the exact ratio $8/11$. The deep test on $[3/8,.38]$ only finds a dense unit under a score hypothesis. A [separate argument](around-three-eighths.md) establishes disconnection on the smaller interval $[.37495,.37505]$. The deep test alone gives no such classification on $[3/8,.38]$.

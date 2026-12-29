# Disconnection and all maximizers at three eighths

[Exact checks](../intervals/three-eighths/) · [Smaller problem](thirds-terminal.md) · [Status and dependencies](intervals.md)

**Theorem for review.** Let $q\ge2$ and $t\ge1$ be integers, $n=(8q+3)t$ and $d=8t$. Among all $n$ by $n$ binary matrices with row and column sums $d$,

$$\max \operatorname{tr}((AA^\top)^2)=(4096q+180)t^4.$$

Up to independent row and column permutations there is exactly one maximizer. It consists of $q-1$ complete $8t$ blocks and one block of side $11t$. The latter is the bipartite complement of two complete $3t$ blocks and the block $R_t$ of side $5t$ defined [here](thirds-terminal.md). In particular every maximizer is disconnected. The maximum number of unoriented four-cycles is the displayed trace less $nd(2d-1)$, divided by four. At $q=2,t=1$ this gives 1,523 squares.

The proof uses a new inequality on four sampled rows and five columns. It overcomes the particular obstruction on [p. 24 of Five Sevenths](Wanless-Five-Sevenths.pdf#page=24). The argument is computer-assisted. The arithmetic has two implementations. The graph deductions are for mathematical review. No general-degree Lean claim is made.

## 1. Normalization and the child problem

Give each vertex mass $\lambda=1/d$. Use weighted sums for integrals, including all shared indices of products. Let $T$ denote the fourth trace in these units, $|A|$ edge mass and $N$ side mass. For a block with line degrees at most one, its deficit is $N-|A|$. Put $a=3/8$, $g=45/1024$, $m=q-1$. Write $G(v)$ for the optimum of $T$ at degree $v$ on side $1+v$, less $v^4$, on the original grid. Complementation changes only the constant singular value, so $1+G(v)$ is the degree-one optimum there. At $v=a$, the [two-thirds theorem](thirds-terminal.md) with quotient three gives

$$G(a)=a^4(2+2/9)=g.$$

Thus the construction scores $q+g$. Its residual is connected since each component would require mass at least one on each shore and $1+a<2$. We prove that for any regular competitor with $\Delta=q+g-T(A)\le10^{-9}$ there is a cut whose error is controlled by $\Delta$.

We will use the following **growth estimate** on the same grid,

$$G(v)\le g-.04p\qquad (p=a-v,\quad 0\le p\le .0075). \tag{1}$$

To see this, let $Q$ be a degree-$v$ optimizer. If $T(Q)<v^4+g-.04p$ there is nothing to prove. Otherwise $T(Q)>(7/8)(1+v)v^3$. Indeed the difference of the lower threshold and this last expression is positive at $a$ and has derivative $.04+v^3/2-21v^2/8<0$ on $[.3675,a]$.

Let $u v^2$ be the hole mass of a heaviest whole $v$-square. The two neighborhoods at each kernel entry span such a square or a lighter one. Thus $T(Q)\le (1-u)(1+v)v^3$ and $u<1/8$. Normalize by $v$ and delete the heaviest square with its lines. The deficit grows from zero to $u$. By the [single-deletion estimate](earlier/Wanless-Variable.pdf#page=2), the remaining block $D_0$ in original units has

$$T(D_0)\ge G(v)-2v^4u^2(1+u),\qquad |D_0|=v-v^2u.$$

Now use vertex mass $\lambda/a$, regardless of $v$. The remaining side becomes exactly $8/3$, the degrees are at most one and the deficit becomes

$$e'=p/a^2+(v/a)^2u\le .0075/a^2+1/8<.18.$$

The [sharp comparison and its extension](thirds-terminal.md) at this one side imply

$$G(v)\le g-.295a^2p+v^2u\,[2v^2u(1+u)-.295a^2]\le g-.04p.$$

Here $2u(1+u)\le .28125$ and $.295a^2>.04$. This proves (1) without assuming an optimizer at any nearby ratio splits.

## 2. Finding a cut for every quotient

Delete $q-2$ heaviest whole unit squares with their lines. Write $u$ for the current hole mass, $h$ for the change of deficit $e$, and $E$ for the trace loss beyond one. The only removal input is the analytic estimate on [Variable, pp. 2–3](earlier/Wanless-Variable.pdf#page=2), using [Peeling, pp. 3–5](earlier/Wanless-Peeling.pdf#page=3). For $u\le1/8$,

$$E\le f(u)h,\qquad E\le2(1-u)h-u^2,\qquad f(u)=2u(1+u).$$

As in the [two-thirds calculation](thirds-terminal.md), let $Z$ be the largest hole mass so far, initially zero, and $W_-$ the sum of downward deficit changes in absolute value. Then $\sum E\le f(Z)e-1.45W_-$. Indeed, putting $C=.332>a-g+10^{-9}$, before the next step $N\ge3+a$ and

$$N-C-f(Z)e\le T\le(1-u)(N-e).$$

Starting with the empty prefix this gives $u\le C/N<.1$ inductively. At $N=2+a$ the inherited cap $1-Z$ gives $(1-Z-f(Z))e\le C-NZ$, hence $e\le C$ since $N\ge(3+2Z)C$. In applying the numerical tests retain the exact identity after $k$ steps, $T_k=q-k+g-\Delta-\sum E$. The rounded constant $C$ was only for bounding the hole mass and deficit. The [first and second comparisons](../intervals/three-eighths/#uniform-comparisons-at-the-fixed-ratio) force $e<.03$ since $f(Z)\le2.25Z$.

**Sharper prefix bound.** For any such deletion sequence with all $u\le1/8$ and final $e\le .06$ we have $\sum E\le P(e)=2e^2+8e^3/3$. This is the argument of [Path, p. 3](earlier/Wanless-Path.pdf#page=3) with a slightly longer range. If $W_-\ge .05$ the previous bound is negative. Otherwise all intermediate deficits are at most $.11$. For consecutive deficits $b,c$ the sum of the two old shortages on the selected lines is $u-(c-b)\le 2b$, so $u\le b+c$. On increases use

$$P(c)-P(b)-f(b+c)(c-b)=2(c-b)^3/3.$$

On decreases use $P'(.11)<1.75\le 2(1-u)$. Summation proves the bound.

At side $2+a$, $P(e)\le .063e$. The low comparison therefore forces some kernel entry above $.97$. Padding the corresponding neighborhoods gives a unit with holes below $.03$. Delete a heaviest one. Each outgoing strip has mass at most the holes, so the new deficit is below $.06$. On the consecutive ranges $[.00585,.007]$, $[.007,.012]$, $[.012,.06]$, $P(e)/e$ is bounded by $.015,.025,.13$, respectively. The near, middle and far comparisons now imply

$$e<\eta=.00585.$$

The deleted union and remainder form a matched cut of side masses $m$ and $1+a$. By regularity this deficit equals the crossing mass in each direction.

## 3. Moving the cut

Minimize $e+\tau p$ with $\tau=.62$ over whole matched cuts of masses $m+p,1+v$ with $p+v=a$, $p,v\ge0$ and $h\le1/4$, where $h$ is the mean of the row and column symmetric-difference masses from the initial cut. Now $e$ refers to the crossing mass in one direction. Then $e+\tau p<\eta$. Counting edges with exactly one changed end gives $2h(1-h)\le2(e+\eta)$ by regularity and the product bound on the two changed sets. Consequently $h<.012$ and $p(1+\tau-.012)<2\eta$ since $p\le h$. In particular $p<.0075$, $v>.3675$.

Write the blocks as $B,X,Y,D$ in reading order. Let $\alpha,g_j$ be the row and column degrees of $X$, and $f_i,\beta$ those of $Y$. Write $A',B',F,H$ for maxima of $\alpha,\beta,f_i,g_j$. Swaps on one shore or moving one row and one column together increase $h$ by at most $1/d\le1/8$. Thus optimality gives

$$A'+F\le1,\quad B'+H\le1,\quad F+H\le1+\tau,\quad A'+B'\le1-\tau\quad(p>0),$$

where only the last inequality requires $p>0$. For example, growing the first block changes $e$ by $\lambda(1-f_i-g_j)$ less the mutual edge mass. The shrinking formula uses $\alpha_i,\beta_j$. Growth is allowed since $v>0$ on the grid.

## 4. Repair and grouping

Use $L=1-a-a^2=31/64$, $W=.817$, $w(z)=(1-v/2)z\le Wz$ and $A_0(z)=[z-v(z-v)_+]/2$. The ordinary repair and crossing estimates of [Five Sevenths, p. 9](Wanless-Five-Sevenths.pdf#page=9) give

$$
\frac{T(A)-T(B)-1-G(v)}4
\le -Le+2.5e^2+\int_X [A_0(\alpha)+w(g_j)]+\int_Y [A_0(\beta)+w(f_i)]. \tag{2}
$$

For clarity, the complement of $D$ has degrees $v+f_i,v+g_j$. Repair it down to $v$ by first deleting edges between excessive endpoints. Once their rectangle is empty, for an excessive pair $i,j$ choose a neighbor $k$ of $j$ and then a neighbor $l$ of $i$ missed by $k$. Both intermediates are neutral. Delete $il,kj$ and insert $kl$. The last choice exists since $i$ has larger degree than $k$. The complement expansion and the integrated kernel bound in (1)–(2) on the cited page give a gain in $T(D)/4$ of at least

$$(1-v-v^2)e-\tfrac12(1-v)\left(\int f_i^2+\int g_j^2\right)-1.5e^2.$$

The repaired block has trace at most $1+G(v)$. The four-block crossing bound (3) there costs $e^2$ and the displayed endpoint integrals in (2) with $w(z)$ replaced by $z/2$. Adding gives (2).

For charges $x,y\in[0,M]$, use $x+y\le M+xy/M$. Since $A_0(z)\le\min(.4,z/2)$, use caps $\max(.4,WH)$ and $\max(.4,WF)$ on the two orientations. Their sum is at most $\gamma=1.325$ by the move bounds. Extending products from crossing edges to all pairs costs at most $We^2/.4$ in total. Therefore

$$C_B=m+p-T(B)\le p+4[\gamma-L+(2.5+W/.4)e]e+\Delta
\le p+3.47e+10^{-9}<.0205.$$

Here $3.47\tau>1$. Apply the analytic grouping lemma and diagonal estimate (4) of [Bands, pp. 7–9](earlier/Wanless-Bands.pdf#page=7). Its selection uses the [one-third paper, pp. 17–18](Wanless-Third.pdf#page=17). The needed checks are $d\ge8$, $p,C_B<.033$, $5.5(C_B-e)+e<1$ and $.13(k+p)-C_B+.87e>0$ for $k\ge2$. No interval certificate from Bands is used.

Group $B$ into $m$ matched labels. Let $I$ be the mass of its edges between unlike labels and $S=e+I\le C_B$. For $m=1$ take $I=0$. Each group has mass at least $1-2S$ on each shore. No vertex has more neighbors in another single group of $B$ than in its own. For a row let $l_{ij}$ be its degree into another label $j$, $l_i=\sum_j l_{ij}$, $d_i=\alpha_i+l_i$, with primed versions using $\beta$ for columns. Then

$$
\begin{aligned}
\mathcal D&=\int(d_i^2+\sum_j l_{ij}^2)+\int((d'_k)^2+\sum_j(l'_{kj})^2),\\
T(B)&\le m+p^3-4S+2\mathcal D+4[1.10(p+S)S+.5I^2].
\end{aligned}
$$

## 5. Paying for crossings

Set $A_1(z)=A_0(z)+z/2$, $H_{ij}=\alpha_i+(l_i+l_{ij})/2$ and

$$R_i=\alpha_i A_1(\alpha_i)+\sum_j l_{ij} H_{ij},\qquad
\mathcal R=\int R_i+\int R'_k+\int_X w(g_j)+\int_Y w(f_i).$$

This collects $\mathcal D/2$ and the integrals in (2). Combining the bounds gives

$$
\Delta/4\ge (.01-p^2/4)p+(1+L)e+I-\mathcal R
-1.10(p+S)S-.5I^2-2.5e^2. \tag{3}
$$

Take $\rho=.78$. Own-label preference gives $H_{ij}\le(1+\alpha_i)/2$. Cap that charge at $\rho$, paying for the excess by raising $A_1(z)$ to

$$A_*(z)=A_1(z)+(z/2+.5-\rho)_+(1-z)/z,\qquad A_*(0)=0,$$

since $l_i\le1-\alpha_i$. We have $A_*(z)\le z$. The shift is active only for $z>.56$ and is at most $\rho-\sqrt{2\rho-1}<.3675(.56-.375)/2$. Put $u=\max(.275,WF)$, $u'=\max(.275,WH)$. The move bounds give $u+u'\le\gamma$ and $A_*(\alpha_i)+u\le\gamma$ since $\alpha_i+F\le1$ and $1+.275<\gamma$. Likewise $A_*(\beta_k)+u'\le\gamma$.

We claim

$$\mathcal R\le\gamma e+\rho I+3.22 eS+6.8 S^2. \tag{4}$$

**Positive offset.** If $p>0$, use the greater of the two charge maxima on each exterior orientation as cap. Both caps are at most $W$, since $A'+B'\le .38$. Their sum is at most $\gamma$ by the mixed and move bounds. Raise them to sum $\gamma$ within $[\gamma-W,W]$. Pair the two charges at each edge as in section 4 and extend products to all pairs. Their cost beyond $\gamma e$ is at most $W[1/(\gamma-W)+1/W]e^2$ by convexity. On internal crossings pair at $\rho$, bounding each capped charge by its endpoint degree $d_i$ or $d'_k$. The cost is at most $\rho I+S^2/\rho$. These bounds imply (4).

**Zero offset.** Let $c=\gamma-u-u'\in[0,.775]$, $A_r=\gamma-u$, $A_c=\gamma-u'$. Set $s_i=\min(1,\alpha_i/A_r+l_i/\rho)$ and transpose with $A_c$ for $s'_k$. Write $J_1=\int s_i,J_2=\int s'_k$. The shifted and capped row charge is at most both $d_i^2$ and $A_r\alpha_i+\rho l_i$. Since $d_i^2\le(A_r\alpha_i+\rho l_i)(\alpha_i/A_r+l_i/\rho)$ by Cauchy–Schwarz, the two bounds together bound the charge by $(A_r\alpha_i+\rho l_i)s_i$. On $X$ use $w(g_j)\le u'(1-s_i)+Wg_j s_i$ and transpose on $Y$. With $\mathcal I$ the internal crossings, this yields

$$
\begin{aligned}
\mathcal R\le {}&We(J_1+J_2)+(\gamma-c)e\\
 &+ c\left(\int d_i s_i+\int d'_k s'_k\right)
 +(\rho-c)\int_{\mathcal I}(s_i+s'_k).
\end{aligned}
$$

Write group sizes as $1+a_j,1+b_j$. Each list of offsets sums to zero. A negative offset of magnitude $b$ forces at least $b$ deficit on each line of the opposite group. Thus each negative total is at most $S/(1-2S)$. This first gives every size at least $1-S/(1-2S)$, so repeating the estimate bounds each signed total in magnitude by $1.04S$. The positive totals equal the negative totals in magnitude. Inside the matched groups hole degrees are $d_i+b_j$ and $d'_k+a_j$. Hole mass is $S+\sum_j a_j b_j\le S+2.17S^2$. Using $s_i+s'_k\le1+s_i s'_k$ on those holes and on $\mathcal I$ bounds the cost beyond $\gamma e+\rho I$ by

$$We(J_1+J_2)+c[2.17S^2+1.04S(J_1+J_2)]+\rho J_1J_2.$$

Indeed the two linear mass terms are $cS+(\rho-c)I=ce+\rho I$. With $r_1=\min(\rho,A_r)$ and $r_2=\min(\rho,A_c)$ one has $J_i\le S/r_i$, $r_i\ge.508$, $c\le r_i$. Thus $2W/.508<3.22$ and $2.17(.775)+2(1.04)+\rho/.508^2<6.8$, proving (4).

## 6. Strictness and equality

In (3) charge $1.10pS$ at rate $1.10(.0075)$ on $e+I$. Using (4),

$$\Delta/4\ge .009p+.15e+.211I-7.9S^2-3.22eS-.5I^2-2.5e^2
\ \ge\ .009p+.003S.$$

For the second inequality subtract $.003S$ and use $I=S-e$. The quadratic is concave in $e$ at fixed $S$ and in $S$ at fixed $e$. Check $(e,S)=(0,0),(0,.0205),(.00585,.00585),(.00585,.0205)$, using concavity also on the diagonal $S=e$. The last margin is $.000008149$. The [rational checks](../intervals/three-eighths/scalars.py) verify these constants.

A maximizer has $\Delta\le0$. Hence $p=e=I=0$. All $m$ labels must each have mass at least one on each shore by regularity, and their total is $m$. Thus each is a complete component. Equality in the residual forces the stated child, and conversely that construction attains the score.

If the graph is connected, contracting the $m$ labels and the residual to $m+1$ vertices requires at least $m$ edges between groups, so $I+2e\ge m/d^2$. Dividing the trace loss by four gives the additional lower bound

$$C_4^{\max}-C_4(A)\ge\min\{2.5\cdot10^{-10}d^4,\ .0015(q-1)d^2\}.$$

These results concern the exact ratio $3/8$. A [subsequent interval argument](around-three-eighths.md) handles a neighborhood of this ratio. The unrestricted conjecture remains open.

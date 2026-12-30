# Four below a multiple of the degree

[First calculation](../checks/shortfall_four.cpp) · [Second calculation](../checks/four_replay.cpp) · [Direct controls](../checks/shortfall_four_graphs.py) · [Independent checks](four-audit.md) · [Verification](verification.md)

**Computer-assisted theorem for review.** Let $d\ge5$, $q\ge1$, $m=d-4$ and $n=qd+m$, all integers. For simple $d$-regular bipartite graphs on $n$ vertices per shore,
$$
\boxed{\max C_4=\frac{qd^4+m^4+R-nd(2d-1)}4},
\qquad R=256(\lfloor d/4\rfloor-1)+\rho_{d\bmod4},
\qquad (\rho_0,\rho_1,\rho_2,\rho_3)=(0,4,32,84).
$$
There is a unique maximizer up to independent permutations of the shores. It has $q-1$ complete $d$-blocks and one component of side $2d-4$. Thus $b=2d-4$ outside the complete components. In particular every maximizer is disconnected for $q\ge2$.

The new ingredient is a bound on the first trace using the support of the deficiencies left for the final deletion, even when the last crossing matrices have different sizes. The calculation also improves the crossing-walk bound and uses a common slope for the earlier deletions. The degree-nine [+93 control](joint-deficiency.md) remains a separate test of the preceding method.

## 1. Construction and reduction

Write $J_k$ for a full square of side $k$, $\oplus$ for disjoint union and a bar for bipartite complementation on the indicated side. For any $N\ge k>0$ define a construction $A(N,k)$ as follows. If $N=jk$, take $jJ_k$. If $N=jk+a$ with $0<a<k$, take
$$
(j-1)J_k\oplus\overline{J_a\oplus A(k,a)}.
$$
The answer above is $A(n,d)$. Use $T(M)=\operatorname{tr}((MM^\top)^2)$. At regular degree $d$ on side $n$, $T=4C_4+nd(2d-1)$. Complementation changes only the constant singular direction in absolute value. The construction therefore has trace
$$
F(N,k)=\lfloor N/k\rfloor k^4+F(k,N\bmod k),\qquad F(N,0)=0.
$$
In particular $F(d,4)=256\lfloor d/4\rfloor+\rho_{d\bmod4}$. The identity $F(d,m)=m^4+F(d,4)-4^4$ follows by one Euclidean step on the larger of $4,m$ as a degree on side $d=m+4$, or directly at $4=m$. This gives the claimed trace.

Strip all complete components from a maximizer. The rest is optimal on its own side $Qd+m$ by additivity. We will force $Q=1$. Then Section 6 classifies the last component.

* At $d=5,6$ use the [one-third theorem](Wanless-Third.pdf#page=1), and at $d\ge88$ use the [uniform theorem](twenty-two.md).
* At $7\le d\le87$ assume $Q\ge2$. The [fixed-shortfall bound](near-multiples.md) gives $Q\le14$. Every $d$ by $d$ block has at least two holes by [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur). This persists after deleting lines.

The comparison below also covers four inner problems at $8\le d\le11$ with $m=4$ and $Q=2$. For both sets of inputs use
$$
s=d-m,\quad H=sm,\quad R=F(d,s)-s^4,\quad D=md^3-m^4-R.
$$
For the inner inputs $F(d,s)-s^4=F(d,4)-4^4$ by the same identity. We use the attainable trace $Qd^4+m^4+R$ throughout.

## 2. Earlier deletions at a common slope

Use the [deletion states](shortfall-three.md#2-deletion-states) and their first-step bound without change. With $k$ deletions left the matrix has side $N=kd+m$, missing degree $c=Nd-|M|$, and $S$ bounds the accumulated trace removed less $(Q-k)d^4$. Delete a heaviest square of side $d$, writing
$$
M=\begin{pmatrix}B&X\\Y&C\end{pmatrix},\qquad
e=d^2-|B|,\quad x=|X|,\quad y=|Y|,\quad h=x+y-e.
$$
Here $|\,\cdot\,|$ counts ones. The new missing degree is $c+h$. By the kernel bound,
$$
2\le e\le U=\left\lfloor\frac{D+S-d^2c}{Nd-c}\right\rfloor .
$$
The programs check $Nd>c$ and $4U\le d^2$ whenever $U\ge2$. By [quarter removal](quarter-removal.md) the score $T(M)-T(C)-d^4$ is at most
$$
L(e,h)=\begin{cases}
\lfloor\mu(e)h\rfloor&h\ge0,\\
2(d^2-e)h&h<0,
\end{cases}\qquad
\mu(e)=(2d^2+4e)e/d^2 .
$$

**A retrospective bound valid for any number of deletions.** Suppose the final heaviest square has $e$ holes, with $4e\le d^2$. Every earlier heaviest square had $e_i\le e$ holes, since its choice included every square that survived. At positive increments $h_i$ use $\mu(e_i)\le\mu(e)$. At negative increments use
$$
2(d^2-e_i)\ge2(d^2-e)\ge\mu(e).
$$
Multiplication by $h_i<0$ gives the required upper bound in this direction too. As $\sum_i h_i=c$ before the final step, its prior score is at most
$$
S_e=\min(S,\lfloor\mu(e)c\rfloor).
$$
This also holds with an upper endpoint $u\ge e$ in place of $e$ when $4u\le d^2$.

For the regular first deletion use $h=e$ and the minimum of $L(e,e)$ and the two [first-step evaluations](shortfall-three.md#2-deletion-states), using thresholds $d-1$ and $d-2$. For intermediate deletions use every $\max(-U,2-2c,-c)\le h\le U$ and update to $(c+h,S+L(U,h))$. At fixed $k,c$ retain the largest upper score, since larger $S$ can only enlarge the feasible ranges and scores.

Keep $Q=2$ separate. For $3\le Q\le14$ the first implementation pools equal states across quotients. The second propagates each quotient separately and takes the maximum at each $c$ only before the last step. The earlier hole counts are all bounded by the last one, so $c\le(Q-1)e$. For the pooled comparison use the weaker $c\le13e$.

## 3. Counting the holes reachable from crossing edges

The following refinement holds for any $d$ and any exterior side. Let $F_0=J_d-B$. At a hole $ij$ of $B$ write $a_i,b_j$ for the row and column counts in $F_0$ and $p_i,q_j$ for the crossing degrees on those lines. Put $\alpha=p_i/a_i,\ \beta=q_j/b_j$. These ratios are in $[0,1]$ and sum over holes to $x,y$, respectively.

At an edge $iz$ of $X$ write $g_z$ for its column degree there. The first term of the [crossing expansion](shortfall-two.md#3-counting-the-crossing-walks) satisfies
$$
\sum_{iz\in X}(BB^\top X)_{iz}
\le\sum_{iz\in X}\left((d-a_i)g_z-\sum_{j:F_{0,ij}=1}(g_z-b_j)_+\right).
\tag{1}
$$
Indeed the common internal neighbors of $i$ and another neighbor $k$ of $z$ number
$d-a_i-a_k+\sum_j F_{0,ij}F_{0,kj}$. After summation the $a_k$ terms total $\sum_{iz\in X}a_i g_z$. For fixed $i,z$ and a hole $ij$, at most $\min(g_z,b_j)$ of those $k$ meet the same hole column. Combining these terms proves (1), including $k=i$. The correction is an inequality after summation. It preserves the positive part separately at each incidence.

Now take the last deletion. The exterior side is $m$, with $f=c+h-H$ holes. Transpose to have $x\ge y$. Let $A,B'$ be the maximum row and column hole degrees of $B$. Use the [original-square ranges](shortfall-three.md#3-keeping-the-original-squares)
$$
\begin{gathered}
x+y=e+h,\qquad \max(0,e-c)\le y\le x\le\min(e,H+f),\\
\min(A,B')\ge\lceil e/d\rceil,\quad A+B'\le e+1,\\
A\le\min(d-\lceil y/m\rceil,m+e-x),\qquad
B'\le\min(d-\lceil x/m\rceil,m+e-y).
\end{gathered}
$$
For $X$ put $G=\min(d-B',x,s+f)$, and at a hole with counts $a,b$ put $p_*=\min(a,m,x)$. The bounds $g_z\le G$ follow by swapping a column and counting the available edges and exterior holes. On an edge of that row we also have $g_z\le e+1-a$ by counting the crossings off that row.

**Charging the second moment.** For a nonnegative price $\lambda$, subtract $\lambda g_z$ on each edge in $X$. Restore at most $\lambda M(x,G)$ where
$$
M(x,G)=\min\{Gx-r(G-r),sx+Gf\},\qquad r=x\bmod G.
$$
Set $M(0,G)=0$. Indeed the total removed is $\lambda\sum_z g_z^2$. The first bound fills lines to capacity as in [terminal concentration](joint-deficiency.md#3-concentration-across-terminal-lines). For the second use $g_z\le s+v_z$, where $v_z$ counts holes in the corresponding column of $C$ and $\sum_z v_z=f$. Use the transposed cap $L'=\min(d-A,y,s+f)$ for $Y$.

By (1) the line expression for $X$ becomes
$$
W_X(a,b)=\max_{1\le g\le\min(G,e+1-a)}
\{2(d-a)g+p_*(2\min(m,d-g)+g)-2a(g-b)_+-\lambda g\}.
$$
Take zero if $x=0$. Define $W_Y$ by transposition. To pass from edges to holes distribute each edge contribution equally over the $a$ holes of its row. This gives the factor $\alpha$ and the displayed $-2a(g-b)_+$ after doubling (1). Increasing the actual $p_i$ to $p_*$ in the positive term is valid for every $g$. The mixed term in the crossing expansion is at most $4xy-4\sum_{ij\in F_0}p_iq_j$.

For $i,j\in\{0,1\}$ maximize
$$
2d(a+b)-4ab+\min(e,ab)+iW_X+jW_Y-4ijab
$$
over $1\le a\le A,\ 1\le b\le B'$ to obtain $V_{ij}$. Interpolate in $\alpha,\beta$. The terminal score is at most
$$
\begin{aligned}
E_\lambda={}&-4d^2e+2e^2+4xy+\lambda(M(x,G)+M(y,L'))\\
&+\max_{\max(0,h)\le z\le y}
\{(z-h)V_{00}+(x-z)V_{10}+(y-z)V_{01}+zV_{11}\}.
\end{aligned}
$$
Here $z=\sum\alpha\beta$ before maximization. Minimize over $\lambda\in\{0,\lfloor d/2\rfloor,d,2d\}$ **for the whole block**, then maximize over $x,A,B'$. Call this bound $E_*$. The primary calculation needs only the endpoints in $z$ and the endpoints and breaks $s,b$ within the $g$ range. The second loops over all integers in each range. The affine expression in $z$ has integer endpoints.
## 4. Returning the final support constraint to the first step

Suppose $Q=2$. The first square has exactly $c$ holes. The [joint deficiency identities](joint-deficiency.md#1-the-joint-constraints) show that its crossing edges must meet the support of the shortages in the last matrix. Thus every first row and column hole count is bounded by
$$
\boxed{K=\min(d-1,m+e-h).}
$$
Indeed at most $m+e-y$ columns and $m+e-x$ rows are deficient, and $x,y\ge h$. The $d-1$ bound follows from swapping a line at the first step since $c>0$. This works even if $h<e$. In particular, near saturation the first step cannot spend most of its holes on a line longer than the support available at the second step.

Use $a,b$ now for first hole counts. Put $G_1=d-\lceil c/d\rceil$, $r_1=c\bmod G_1$, $P_1=cG_1-r_1(G_1-r_1)$. The first exterior side is at least $d$, so the external common-neighbor cap is $d-g$. Replace $p_*$ by the actual $a$ and apply (1) at this first step. The contribution of one orientation is at most $2da+W(a,b)$, with
$$
W(a,b)=\max_{1\le g\le\min(G_1,d-b,c+1-a)}
\{(2d-3a-\lambda)g-2a(g-b)_+\}.
$$
Every exterior crossing degree is at most $G_1$ by a swap, so the two moment charges together cost at most $2\lambda P_1$. Here both crossing counts equal $c$ and both ratios are one. Bound the internal hole trace per hole by $ab$. This gives the first-score estimate
$$
S_*=\min_\lambda\left(2\lambda P_1+
c\max_{\substack{1\le a,b\le K\\ a+b\le c+1}}
[-4d^2+6c+4d(a+b)-7ab+W(a,b)+W(b,a)]\right).
$$
The prices are the same four choices as in Section 3. This step does not use any whole-line replacements.

For example take $d=11,\ s=4,\ Q=2,\ c=20,\ e=29,\ h=27$. Then $f=19$, $K=9$. The old accumulated upper score is 1064. The terminal price bound gives $E_*=811$, the loss from the last square is at least 1501 and $R=340$. The test leaves $1064+811-1501-340=34$. Returning the support cap gives $S_*=920$ and excess $-110$. This is an unsaturated terminal example.

## 5. Integer certificate

The last square has $f=c+h-H$ holes. Use $0\le f\le m^2$ and the [loss bound](shortfall-three.md#2-deletion-states)
$$
P(f)=\max\{(2m^2-f)f,\ f(4m^2-2m(f+1)+f)\}.
$$
Enumerate $\max(-U,H-c)\le h\le U$. For each such $h$ start with
$$
l=\max(2,|h|,\lceil c/(Q_{\max}-1)\rceil),\qquad
u=\min(U,h+2c),
$$
where $Q_{\max}=2$ or 14 for the corresponding group. Skip empty intervals. Apply these tests also on subintervals $[l,u]$.

1. Require $l(Nd-c)\le D+S_u-d^2c$ and $S_u+L(u,h)-P(f)\ge R$. Use the common slope from Section 2. Both upper scores are nondecreasing in the upper endpoint.
2. Apply the [moving-group estimate](shortfall-three.md#4-letting-the-final-two-groups-move) with $c,l,u,f$. When its size guard holds, require $S_u+E_1\ge R$. Here $E_1$ bounds the whole remaining trace less $d^4+m^4$, so there is no separate loss charge. On a surviving nonsingleton interval bisect and repeat.
3. At a singleton $e$ use a cheaper version of Section 3 before the full comparison. With price zero drop the maximum-degree split, allow $1\le a,b\le d,\ a+b\le e+1$, use $p_*=\min(a,m)$ and $G=\min(d-\max(\lceil e/d\rceil,b),s+f)$ on the row, transposed on the column. Keep $g\le e+1-a$. A zero cap forbids that active corner. By symmetry the one-active maxima coincide. Thus take $4xy\le(e+h)^2$ and maximize with $2\max(0,h)\le2z\le e+h$. This enlarged interval has integral endpoints in $2z$. Round the final bound down. Require $S_e$ plus this score less $P(f)$ to reach $R$.
4. Enumerate Section 3 and require $S_e+E_*-P(f)\ge R$. An empty maximum excludes the profile. For every survivor the code checks $Q=2$ and then requires $\min(S_e,S_*)+E_*-P(f)\ge R$.

The two independent arithmetic implementations give identical results.

| Comparison | Outer, $7\le d\le87$ | Inner, $8\le d\le11$ |
|---|---:|---:|
| Quotient groups | 162 | 4 |
| Calls to the moving-group estimate | 646,123 | 832 |
| Detailed terminal profiles with a finite bound | 1,045 | 60 |
| Remaining before Section 4 | 17 | 3 |
| Remaining with Section 4 and $K=d-1$ | 17 | 3 |
| Remaining with the actual support cap | 0 | 0 |
| Largest final excess among detailed profiles | −9 | −24 |

The 17 outer survivors were at degrees 11, 12 and 13 with counts 10, 3 and 4. The inner three were at degree 11. Removing only the support constraint while retaining the new first-step formula leaves all 20. The largest final excess concerns the last comparisons run. It gives no sharp connected loss.

Run `make shortfall-four`. The summary and detailed tables are compared byte for byte. The two calculations share the mathematical estimates. The second uses the alternative first-step and moving-group arithmetic from the [shortfall-three replay](../checks/shortfall_replay_common.hpp), scanning every integral hole difference through degree 23. At larger degrees it uses the vertices of the feasible polygon, forming the two cut inequalities directly. The [small controls](../checks/shortfall_four_graphs.py) check (1) on 74,088 binary block pairs with the required row domination and count the squares in 168 constructions.

The [direct terminal census](../checks/shortfall_four.cpp) also checks both the coarse and the priced estimates on 245,821 labeled matrices with $d=3,\ m=2$, a heaviest leading square and at least one hole in that square. This test extends beyond the quarter hypothesis. If $\lceil e/d\rceil=d$, swapping forces $x=y=0$ and only the $00$ corner can have weight. The code treats this case explicitly. A [regular example on side 23](joint-deficiency.md#a-graph-with-the-same-hole-counts) separates realization of the hole counts from attainment of the old upper scores.

## 6. Equality and scope

At $Q=1$ the remaining side $d+m<2d$ forces connectedness, since each component needs at least $d$ vertices on each shore. Complement it to degree $m$ on side $2m+4$.

* For $m=1,2,4$ this side is a multiple of $m$. Equality in $T\le Nm^3$ forces all blocks complete, since a full kernel at each edge makes the two neighborhoods a complete component. For $m=3$ the one-third theorem at side 10 leaves a complement of a matching on side four.
* For $m=5,6,7$ apply the [one-below](one-below.md), [two-below](shortfall-two.md) and [three-below](shortfall-three.md) theorems, respectively.
* For $8\le m\le11$ use the inner comparison. If no complete block existed at degree $m$ and side $2m+4$, this would be a residual quotient-two problem, which Section 5 excludes.
* For $m\ge12$ use the one-third theorem with remainder four.

In all cases $m\ge5$ there is a complete $m$-block. The remaining side $m+4=d$ complements to degree four there. The degree-four optimum at every such side is uniquely given by the construction. Use complete blocks for residue zero, the one-third theorem and a matching for residue one, the two-below theorem for residue two and the one-below theorem for residue three. Reversing the complements proves both directions of the equality statement.

The walk correction, common slope and support estimate have variable parameters. The finite proof concerns **shortfall four**. At larger residual quotients the first crossing vectors can lose entries during intermediate deletions. The next question is how to propagate the support and prefix inequalities through those steps without identifying the final shortages with the original crossing vectors. General $b<3d$, general $b<2d$ and a sharp connected loss for arbitrary remainders remain open in this work.

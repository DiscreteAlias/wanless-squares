# Seven below a multiple

[General estimates](deficiency-growth.md) · [Six below](shortfall-six.md) · [Generator](../checks/shortfall_seven.cpp) · [Last comparisons](../checks/seven_detail.cpp) · [Second calculation](../checks/seven_walks.py) · [Verification](verification.md)

**Computer-assisted theorem for review.** Let $d\ge8$, $q\ge1$, $m=d-7$ and $n=qd+m$ be integers. Among simple $d$-regular bipartite graphs with $n$ vertices per shore the largest number of four-cycles is
$$
\boxed{\frac{qd^4+m^4+R-nd(2d-1)}4},\quad
R=2401(\lfloor d/7\rfloor-1)+\rho_{d\bmod 7},
\qquad (\rho_0,\ldots,\rho_6)=(0,7,50,165,340,659,1302).
$$
The [Euclidean construction](multi-deletion.md#2-construction-and-reduction) $A(n,d)$ is the unique optimizer up to independent permutations of each shore. It has $q-1$ complete components and a connected component of side $2d-7$. Thus the side outside complete components is $b=2d-7$. In particular all maximizers are disconnected if $q\ge2$.

Use ordinary counts and $T(M)=\operatorname{tr}((MM^\top)^2)$. For a regular input $T=4C_4+nd(2d-1)$. Write $F(N,k)=\lfloor N/k\rfloor k^4+F(k,N\bmod k)$, $F(N,0)=0$, for the constructed trace. In general let $0<m<d$, $s=d-m$, $H=sm$ and $R=F(d,m)-m^4=F(d,s)-s^4$. Evaluating the recurrence at $s=7$ gives the displayed constants. The new estimates below also apply with other $s$.

## 1. Mixed walks missing at the last cut

After stripping complete components let the residual side be $Qd+m$. It is optimal at that order by additivity. Suppose $Q\ge2$. Repeatedly remove heaviest $d$-squares with their lines. Let $S$ bound the total trace removed in the first $Q-1$ deletions beyond $(Q-1)d^4$. On side $d+m$ write
$$
M=\begin{pmatrix}B_0&X\\Y&C\end{pmatrix},\quad
e=d^2-|B_0|,\quad f=m^2-|C|,\quad
x=|X|\ge y=|Y|,\quad h=x+y-e.
$$
Here $B_0$ is heaviest, $c=(d+m)d-|M|$ and $f=c+h-H$. Let $a_i,b_j$ be hole counts in the rows and columns of $B_0$, with maxima $A,B$. Let $p_i,q_j$ be the corresponding forward degrees in $X,Y$. Write $g_z$ for the column degrees in $X$, $\ell_w$ for the row degrees in $Y$, and $v_z,u_w$ for column and row hole counts in $C$. Then
$$
g_z=s+v_z-\gamma_z,\quad \ell_w=s+u_w-\delta_w,\quad
\sum_z\gamma_z=H+f-x,\quad \sum_w\delta_w=H+f-y.
$$
The shortages $\gamma,\delta$ are nonnegative. Column and row swaps give $g_z\le G=\min(d-B,x,s+f)$ and $\ell_w\le L=\min(d-A,y,s+f)$.

In the [crossing expansion](shortfall-two.md#3-counting-the-crossing-walks) a mixed pair $X_{iz}=Y_{wj}=1$ contributes four precisely when $(B_0)_{ij}=C_{wz}=1$. The [previous bound](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges) already removes $4\sum_{(B_0)_{ij}=0} p_iq_j$ from $4xy$. Let $P$ count pairs **with** $(B_0)_{ij}=1$ but $C_{wz}=0$. These are disjoint from the first deduction. We can subtract a further $4P$.

**A charge at each hole of $C$.** Among the $g_z\ell_w$ pairs at a hole $wz$, at most $\min(e,A g_z,B\ell_w)$ can use an internal hole. Thus
$$
P\ge\sum_{C_{wz}=0}\big(g_z\ell_w-\min(e,A g_z,B\ell_w)\big)_+.
$$
Let $J=\sum g_z^2+\sum\ell_w^2$. The degree identities give $J\le s(x+y)+\sum_{C_{wz}=0}(g_z+\ell_w)$. At price $\lambda\ge0$ the return of the second moment, less the extra deduction, is therefore bounded by
$$
\lambda J-4P\le \lambda s(x+y)+
 f\max_{\substack{0\le g\le G\\0\le l\le L}}
 \{\lambda(g+l)-4(gl-\min(e,Ag,Bl))_+\}. \tag{1}
$$
Both degrees are integers. The same missing cell must support both moment contributions.

**A charge at crossing edges.** For $X_{iz}=1$ and a hole $wz$ there are at least $(\ell_w-a_i)_+$ eligible pairs since only $a_i$ columns are absent from row $i$ of $B_0$. This is at least
$$
(s+1-a_i)_+-(1+\delta_w-u_w)_+.
$$
There are $v_z\ge(g_z-s)_+$ holes in that column. In the negative term at most $G$ crossing edges use the column of any given hole. Put $J_0(t)=\lfloor(t+1)^2/4\rfloor$. We obtain
$$
P\ge\sum_{X_{iz}=1}(s+1-a_i)_+(g_z-s)_+-GJ_0(H+f-y). \tag{2}
$$
Indeed the cost before the factor $G$ is at most $\sum_w u_w(1+\delta_w-u_w)_+\le\sum_w J_0(\delta_w)\le J_0(\sum_w\delta_w)$. The last step holds since $J_0(0)=0$ and its increments $\lceil t/2\rceil$ are nondecreasing. The transpose uses $b_j,\ell_w,L$ and $H+f-x$. With nonnegative weights $\kappa_X+\kappa_Y\le4$ use this weighted sum of the two lower bounds for $4P$. In particular the two estimates cannot each receive weight four.

**A full $C$.** A negative price also works, using the [alternative calculation](terminal-audit.md). If $n=mq+r$, $0\le r<m$, let $D_m(n)=(m-r)q^2+r(q+1)^2$. Balancing any pair differing by at least two decreases its sum of squares. Thus for $\lambda<0$ use $\lambda J\le\lambda(D_m(x)+D_m(y))$. Even when $f=0$, some shortages can be positive. At $d=31$, $c=26$, $e=193$, $h=142$ the retained split has $x=168$, $y=167$. Setting every crossing degree equal to seven would incorrectly discard it.

## 2. Evaluating the terminal bound

For a hole with counts $a,b$ in $B_0$ let $p=\min(a,m,x)$. Use
$$
X_*=\max_{1\le g\le\min(G,d-b,e+1-a)}
\{2(d-a)g+p(g+2\min(m,d-g))-2a(g-b)_+
-\lambda g-\kappa_X(s+1-a)_+(g-s)_+\}.
$$
This is the [corrected crossing count](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges) with (2) subtracted at the edge before averaging. The actual row degree is bounded by $p$ only in the positive terms. Use $Y_*$ with $a,b$ exchanged and $y,L,\kappa_Y$ in place of $x,G,\kappa_X$. On the retained list both sides are active. For $i,j\in\{0,1\}$ maximize
$$
2d(a+b)-4ab+\min(ab,e)-\lfloor\nu/a\rfloor-\lfloor\nu/b\rfloor
+iX_*+jY_*-4ijab
$$
over $1\le a\le A$, $1\le b\le B$, $a+b\le e+1$, giving $V_{ij}$. By bilinear interpolation in the actual ratios of forward to missing degree and the [reciprocal charge](multi-deletion.md#4-the-last-two-steps-and-a-repair), an upper bound on $T(M)-T(C)-d^4$ is
$$
-4d^2e+2e^2+4xy+2d\nu+W+
\max_{z\in\{h_+,y\}}\{(z-h)V_{00}+(x-z)V_{10}+(y-z)V_{01}+zV_{11}\}.
$$
The maximum uses the endpoints of an affine function on a real interval. Use **one** of the following returns $W$ per evaluation.

* For (1), use its right side and $\kappa_X=\kappa_Y=0$.
* For (2), use $\lambda=0$ and add $\kappa_X GJ_0(H+f-y)+\kappa_Y LJ_0(H+f-x)$.
* For the negative price use the balanced return and both $\kappa$ values zero.

Use the old loss lower bound $P_f=\max\{f(2m^2-f),f(4m^2-2m(f+1)+f)\}$ on $m^4-T(C)$. For a surviving optimizer the prior plus terminal upper bounds must reach $R+P_f$.

## 3. A split by the two lowest degrees

The comparisons that still need this split have $Q=2$, $s=7$, $17\le d\le20$, $c\in\{d-1,d\}$ and $e\ge e_0=\lfloor d^2/4\rfloor-2$. These conditions are checked. Write $r,t$ for the minimum row and column degrees of $M$, and $u=d-15$. Both degrees are at least one. Each line in $M$ was an exterior line at the first deletion, where the crossing degree was at most $d-\lceil c/d\rceil$ by swapping.

**If $r+t\le u$**, delete these two lines. Use the [trimming inequality (3)](deficiency-growth.md#2-removing-low-degree-lines-before-repair). The remaining deficiency is at most $k=c-d+u$ and $r^2+t^2\le1+(u-1)^2$. At side $d+m-1$, complementation gives degree $m-1\le12$, so the [classification through degree sixteen](shortfall-six.md#4-equality-and-the-small-degrees) gives the exact trace $d^4+F(d,m-1)$. On side $d+m$ only the constructed lower bound is needed. With $C(k,e)$ the cost in that inequality, require
$$
S+F(d,m-1)-F(d,m)+(2d-1)(1+(u-1)^2)+C(k,e)\ge0.
$$
This uses the general trimming inequality directly. The large-remainder assumption of the separate distribution corollary is unnecessary.

**If $r+t>u$**, any two exterior crossing degrees $g,l$ on opposite shores at the first deletion have $g+l\le2d-u-1=d+14$. At that regular deletion both active ratios equal one. Apply the [linked first bound](multi-deletion.md#4-the-last-two-steps-and-a-repair) at zero prices. At each hole average the two lines over the product of the two sets of incident crossing edges. The new sum bound holds for each pair, so the sum of their separate averages is at most the joint maximum. With
$$
W(a,b,g)=(2d-a)g+2\min(a(d-g),d^2-e_0)-2a(g-b)_+
$$
we may take the prior bound $c(-4d^2+6c+J_d)$, where
$$
J_d=\max\{2d(a+b)-7ab+W(a,b,g)+W(b,a,l)\}
$$
over $1\le a,b<d$, $1\le g\le d-b$, $1\le l\le d-a$, $g+l\le d+14$. This enlarges $\min(ab,c)$ to $ab$ in the internal bound. The four maxima in order are $1032,1133,1245,1384$. Add this new prior to the terminal upper bound and require the same target as in Section 2.

## 4. Schedule and strict comparisons

For $8\le d\le10$ at shortfall seven the [one-third theorem](Wanless-Third.pdf#page=1) gives $Q=1$. At $d\ge154$ use the [21/22 theorem](twenty-two.md). For the remaining degrees the [fixed-shortfall bound](near-multiples.md) gives $Q\le26$. The [one-hole exclusion](two-below.md#1-a-one-hole-block-cannot-occur) gives at least two holes in every $d$-square of the stripped optimizer. The same restriction holds after deleting lines. Run both sets of comparisons against the attainable trace $Qd^4+F(d,m)$.

| Inputs | Degrees | Remainder | Residual quotient |
|---|---|---|---|
| Outer | 11 through 153 | $d-7$ | 2 through 26 |
| Inner | 14 through 20 | 7 | 2 |

The 3,582 inputs include $(14,7,2)$ twice, giving 3,581 distinct triples. Keep $Q=2$ separate and pool larger quotients at the same remaining quotient and deficiency. The inner inputs test the indicated order directly. They make no assumption on the value of the optimum.

Use [the earlier comparison](multi-deletion.md#5-finite-comparison) with [the six-below safeguards](shortfall-six.md#3-finite-proof-of-disconnection). Specifically use the intermediate walk and kernel estimates up to degree 44 and the cheaper signed propagation from degree 45. All preterminal steps check the quarter hypothesis. As in the six-below comparison, if the upper endpoint of a final interval exceeds the quarter threshold, omit both the common-slope restriction and the final signed removal test there. The interval can still use the kernel, the independently guarded moving comparison and the crossing counts. There are 15 final states with a kernel limit above the threshold.

Use the coarse test, the original first or penultimate support bound, repair when applicable, then the four standard prices and eight reciprocal charges of the multi-deletion calculation. This gives 33,557,847 moving comparisons, 1,242,228 inputs after the coarse test, 38,889 strict repair exclusions and 875,116 inputs to the priced test. Keep all singleton boxes that have nonnegative excess. The next calculations start with these **7,538 rows**.

1. For the 2,600 two-deletion rows repeat the first bound with the [support limit using $y$](shortfall-six.md#2-what-remains-when-there-are-two-deletions). Of the 4,938 remaining rows, the five at degree 17 keep their old prior. All others have $d\ge26$ and $e\ge\lfloor d^2/6\rfloor$, verified by the calculation. Apply [the next-square bound](shortfall-six.md#1-returning-the-next-squares-density-to-the-current-deletion) at that threshold to the penultimate step, using forward cap $d$. Always take the smaller prior bound. It suffices on 115 two-deletion and 4,931 larger-quotient rows.
2. On the six remaining rows with $f=0$ use $\lambda=-2d,\nu=0$. On those with $c=5$ use (2) at $\lambda=0$ and $(\nu,\kappa_X,\kappa_Y)=(0,2,2),(3d,2,2),(4d,0,4)$, taking the least upper bound.
3. Otherwise retain the old terminal bound and also try (1) with $\nu=2d$ and $\lambda=\lfloor d/2\rfloor,d$. Keep the least. All larger quotients are now excluded. For every remaining row check **both** alternatives of Section 3.

| Successful test | Rows | Maximum excess in trace units |
|---|---:|---:|
| Prior update | 5,046 | −19 |
| Balanced return | 6 | −304 |
| Edge correction | 1,291 | −114 |
| Hole correction | 238 | −8 |
| Larger minimum-degree sum | 957 | −157 |
| Smaller minimum-degree sum | Same 957 | −536 |

The $-8$ case has $d=18,c=17,e=h=x=y=80,f=20$ and $(A,B)=(5,8)$ or its transpose. The table records bounds on a relaxation. It gives no uniform gap for the connected optimization problem.

## 5. Equality and verification

With $Q\ge2$ excluded, the residual side $d+m<2d$ forces connectedness. Complement on that side to degree $m$, now on side $2m+7$. Complementation changes only the constant singular contribution.

* If $m\le16$ apply the classification through degree sixteen.
* For $17\le m\le20$ the inner tests force a complete $m$-block. For $m\ge21$ the one-third theorem does the same. The remaining side $m+7=d$ complements to degree seven, already classified.

These reductions determine exactly $A(n,d)$, including when $q=1$. Additivity and the reversible trace identities prove both optimality and uniqueness.

Run `make shortfall-seven`. The [schedule check](../checks/seven_schedule.py) validates every input and the [summary](../checks/seven-below.txt), and checks the exact sorted list by digest. The C++ and Python programs independently evaluate the new terminal and two-line comparisons. Python also reconstructs the old terminal excesses. They share the earlier scores and the enumeration of the list. The two runs of the generator used during development, before and after sharing the row maxima across reciprocal charges, agreed on every retained row. They share the same reductions.

The optional `make shortfall-seven-audit` [regenerates the list](../checks/six_enumeration.cpp) before the new estimates, starting only from the parameters. It uses the alternate six-below implementation with an extended degree range. It tests intervals in packets of 64, 16 and 4, scans the smaller crossing total first, and splits both maximum-degree ranges together. Its [comparison](../checks/check_seven_enumeration.py) checks all 293 group counts and the first twelve fields of every retained row. This tests enumeration and the earlier scores separately from the final estimates. The mathematical reductions remain shared.

The [matrix controls](../checks/mixed_controls.cpp) check 245,821 eligible matrices at degree three on side five. In 13,104, dropping the restoration in (2) would make at least one directional bound false. One witness has row masks $(14,13,7,16,24)$ with the least significant bit first. The uncorrected deduction is two and the actual omitted count is zero. A degree-four witness on side seven, $(30,29,43,71,99,116,120)$, attains both corrected directional bounds and the hole estimate with two lost pairs.

This is a computer-assisted argument awaiting external review. It uses no missing historical interval tables. The Lean proof concerns degree six. The next obstacle is controlling spread-out shortages at variable remainder when $Q\ge3$. The uniform bounds $b<3d$, $b<2d$ and the sharp connected loss all remain open.

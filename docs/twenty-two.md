# Complete components for remainders at least 21/22

[Earlier argument](near-one.md) · [Alternative partition](twenty-eight.md) · [Rational replay](../checks/twenty_two.py) · [The one-third paper](Wanless-Third.pdf#page=2)

**Theorem for review.** Let $d,q,r$ be positive integers. Suppose $n=qd+r$, $q\ge2$ and $21/22\le r/d<1$. Every simple $d$-regular bipartite four-cycle maximizer on $n$ vertices per shore has exactly $q-1$ complete components. The remaining component is the bipartite complement of a degree-$r$ maximizer on side $d+r$. Every such choice maximizes.

Write $s=d-r$. The maximum ordinary fourth trace is
$$
\mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r)
=qd^4+r^4-s^4+\mathcal M(d,s).
$$
The second equality uses the one-third theorem. The disconnection proof uses its local rectangular selection estimate on pp. 2–5 and the walk count on pp. 8–9, independently of its interval comparison.

## 1. Finding the partition

Strip all complete components. The remainder still maximizes by additivity. Give each vertex mass $1/d$, including at every integration index. Put $u=s/d$, $v=1-u$ and write the remaining side as $m-u$. Suppose $m\ge3$. For a binary matrix $A$, let $T=d^{-4}\operatorname{tr}((AA^\top)^2)$. This counts closed walks in the order row, column, row, column, using the given masses and allowing repeated vertices. On regular graphs $d^4T=4C_4+nd(2d-1)$ at side $n$. Use $m-2$ complete units and on side $1+v$ complement the union of a full square of side $v$ and a regular matrix of degree $v$ on side one. The constant singular value changes from $v$ to one, and a second singular value $v$ remains. Thus
$$T\ge m-1+v^4,\qquad D=v-v^4\le21/22-(21/22)^4.$$

Apply the [fractional selection rule on page 2](Wanless-Third.pdf#page=2) successively $m-1$ times. For clarity we give the prefix argument for this negative offset. Put $Z=.067$. In the current matrix choose a rectangle with both sides at least $1/2$, allowing splits as in that paper. Write $1+p$ for its average side and $t$ for this average minus its edge mass. Minimize $z=t+p_+/3$. Let $w$ count edges between the selection and previously selected groups and $E$ the trace removed beyond one.

For any prefix with scores at most $Z$ use $U=\sum p_+$, $N=\sum(-p)_+$, $V=\sum t$, $W=\sum w$, $E_*=\sum E$. Then $N\le1.2V$ and the [local estimate (4)](Wanless-Third.pdf#page=4) gives
$$
E_*\le.4U-(1-2.25Z)N-(1-6.25Z)V-.54W.
$$
Indeed the negative case is immediate from (4). For $p>0$ use $p\le3Z$, $t\le Z$ and
$$9Z^2+(9Z+14/3)Z<.4,\qquad -4/3+8.30Z+1-6.25Z<0.$$

Write $k$ for $m$ minus the number of selections. The remaining matrix has edge mass $k+M$ with $M=-u-U+N-V+W$, and trace at least $k-1+v^4-E_*$. The crossing mass of the partition with that matrix as a single group is $\tau=2V-W$, with $0\le W\le V$. These are the counts in (7) on page 6. Thus
$$
E_*+M\le-u-.60U-(2-8.95Z)V+.46W
\le-u-.60U-.70\tau.
$$
Since trace is bounded by edge mass, $.60U+.70\tau\le D$. In particular $\tau<.18$, $U+V\le D/.60$ and $k+M\ge k-u-D/.60>k-1/2$. Both remaining shores have at least this much mass.

When $k\ge2$, also $E_*+(1-Z)M\le-(1-Z)u$, by subtracting $ZM$ in the preceding estimate. Therefore the remaining trace exceeds $(1-Z)(k+M)$ since $Z(k-u)>D$. By the neighborhood padding argument on p. 2 the next score is below $Z$. This proves the induction from the empty prefix. At $k=1$ every group has both sides at least $1/2$.

For masses $r_i,c_i$ of the paired groups write $w_i,z_i$ for outgoing and incoming masses. Then $\tau\ge w_i+z_i\ge r_i+c_i-2r_ic_i$. Thus both sides are at least $1-\tau$. For example, if $r_i\le1$ and $c_i\le1$ the expression on the right is at least $1-r_i$ since $r_i\ge1/2$. When $c_i>1$ use $z_i\ge c_i(1-r_i)$.

As on [page 8](Wanless-Third.pdf#page=8), round to whole vertices with at least $\lceil d/2\rceil$ vertices per group on each shore. The fractional assignment meets these lower bounds since $d\ge22$. With column assignments fixed, an integral optimum exists for rows by integral network flow. Repeat for columns, then minimize $\tau$ among all such integral partitions. Still $\tau<.18$, so the sizes are at least $.82$. Single lines can move, and each sends at least as much to its own group as to any other.

## 2. Counting opposite edges

Let $x_{ij}$ be the crossing cell masses, with $x_{ii}=0$, and put
$$Q=\sum_i w_i z_i,\qquad D_2=\sum_{ij} x_{ij}x_{ji}.$$
The contribution of two opposite crossing steps to the trace is at most $2D_2$. For the contributions $J_3,J_4$ from three and four crossing steps,
$$J_3\le4(Q-D_2),\qquad J_4\le\tau^2-2Q+D_2.$$
For the first, fix the internal step and choose an outgoing and an incoming edge in its group. Their two other labels must differ. For the second, choose two opposite edges with row-to-column labels $i\to j$ and $k\to l$. The tests $i\ne l$ and $k\ne j$ are necessary. Subtract both failures and restore their intersection.

Write $p_i=(r_i+c_i)/2-1$, $t_i=(w_i+z_i)/2$, $l_i=(r_i-c_i)/2$. The hole mass $p_i+p_i^2+t_i-l_i^2$ is nonnegative. As $p_i\ge-.18$ and $t_i\le\tau/2<.09$, we get $p_i>-.10$ and $(-p_i)_+\le t_i/.90$. Put $S=\sum t_i^2$, $L_2=\sum l_i^2$, so $Q=S-L_2$.

In the first display on [p. 9](Wanless-Third.pdf#page=9) replace the four-crossing bound $\tau^2-Q$ by $\tau^2-2Q+D_2$. This subtracts $Q-D_2$ from the first line. The original display uses only the walk count and single moves. Its new quadratic terms are $3\tau^2+2S+2R_2-D_2$, where $R_2=\sum x_{ij}^2\le S+L_2$. The squared crossing degree integrals satisfy $P_i\le t_i+l_i$ and $R_i\le t_i-l_i$. Thus
$$-l_i(P_i-R_i)\le |l_i|(t_i-|l_i|).$$
Use $2+p_i-t_i\ge1.81$ and $|l_i|t_i-.81l_i^2\le.31t_i^2$ to obtain
$$
T\le m-2\tau+3\tau^2+\sum_i[4.31t_i^2+p_i^3+(4p_i-p_i^2)t_i-p_i(P_i+R_i)].
$$
For $p_i=-y<0$ the last three terms cost at most $-2yt_i$. Since $.90y\le t_i\le\tau/2$,
$$4.31t_i^2-2yt_i\le4.31t_i\tau/2-y\tau,$$
using $4.31t_i\ge2y$.

Now write $U=\sum(p_i)_+$ on this integral partition and let $b$ be the largest $t_i$ on a positive group, zero if absent. Since $\sum p_i=-u$, $U+u\le(\tau-b)/.90$. Thus $U^3\le.224\tau U$. We obtain
$$
T\le m-2\tau+5.155\tau^2-u\tau+(4b-.776\tau)U
\le m-2\tau+5.88\tau^2-2.61u\tau+.90u^2.
$$
Bound the last product by $(.806\tau-.90u)^2/.90$ by completing the square in $b$ when its coefficient is positive.

Comparison with $m-1+v^4$ forces $\tau<2.71u$. Indeed $2\tau-5.88\tau^2+2.61u\tau-.90u^2-(1-v^4)$ is concave in $\tau$ and positive at $2.71u$ and $.18$. At the first endpoint divide by $u$ and use $u\le1/22$ in the negative terms. At the second use $1-v^4\le4u$.

## 3. A local charge for holes

Use the notation of [Sections 2–3 of the earlier proof](near-one.md). Here $a_i=1-r_i$, $b_i=1-c_i$, $j=H_i$ is the hole mass in group $i$, $H=\sum H_i$ and $x_{ik}$ are the crossing cell masses. Thus $w_i=r_i b_i+j$, $z_i=c_i a_i+j$, $H=\tau-u+\sum a_i b_i$. Write
$$
A=\tau/(1-\tau),\quad B'=A-u,\quad
s_i=a_i^++b_i^+,\quad n_i=a_i^-+b_i^-,\quad d_i=a_i+b_i.
$$
Positive parts on each shore sum to at most $A$ by summing the incoming or outgoing mass and using $r_i,c_i\ge1-\tau$. Negative parts sum to at most $B'$ per shore. Also $s_i\le A$ by $w_i+z_i\le\tau$. A negative $a_i$ forces $j\ge c_i a_i^-$ and likewise on the other shore, so $n_i\le2j$ whether one or both are negative. Write $N=\sum n_i\le2H$. The positive-positive products sum to at most $\sum s_i^2/4\le A^2/2$, and the negative-negative products to at most $(B')^2$. Mixed products have absolute value at most $\tau j/(1-\tau)$ since positive offsets are at most $\tau$. Hence
$$
H\le\tau-u+A^2/2+(B')^2,\qquad \tau\le u+H/(1-\tau).
$$
In particular $\tau\le.125$, $A\le.143$, $B'\le.10$ and $H\le2.13u$.

Define
$$
P=m-4u+\sum_i [3d_i^2+f(a_i,b_i)]-4\sum_{ik}a_k b_i x_{ik},
\qquad f(a,b)=-6ab(a+b)+3a^2b^2.
$$
Let $J_3,J_4$ count trace walks with three and four crossing steps. We claim
$$T\le P+J_3+J_4-2(Q-D_2)+\sum_i K_i H_i,\tag{1}$$
where, suppressing the group index,
$$
K_i=-2+2B'+8d_i-8ab+2(1+B')(s_i+2n_i)+(9+8B')j.
$$
When both offsets are negative subtract also $2(1+B')(n_i/j-1)_+$ from this expression.

Here are the changes to the [walk estimate in Section 3](near-one.md#3-keeping-the-cubic-terms). Write $h,k$ for the internal hole degrees and $p=b+h,q=a+k$ for the crossing degrees. For a row set $l=\min(p,1-p)$. The single-move estimate there, with outside sizes at most $1+B'$, gives
$$\sum_{t\ne i} r_t p_t^2\le b\sum_{t\ne i}r_t p_t+(1+B')(hl+b^-p)$$
where $p_t$ is its crossing degree into group $t$. Together with the internal square term, the part after the linear term is charged by $(1+B')[h(h+l)+b^-p]$ before the factor two. Since $h+l\le\min(2h,1)+|b|$ and $b^-p\le b^-h$, adding the column version costs at most
$$(1+B')[(1+s_i+2n_i)j+4\int_{\rm holes}hk].$$
This uses $x+y\le1+xy$ on the two truncated values. The remaining terms are as in that proof, retaining $-2(Q-D_2)$ because the opposite bound is $2D_2$ instead of $2Q$. The coefficient from $-4rcj$, the linear terms and $2w_i z_i$ is $-4+8d_i-8ab$. The internal and opposite quadratic terms give $4j^2$. Combine the internal $-3\int_{\rm holes}hk$ before bounding this integral by $j^2$. This proves the displayed $K_i$.

For the extra subtraction when both offsets are negative, $h=p+b^-$, $h+l\le1+b^-$ and $l\le p$. Thus $h(h+l)+b^-p=p(h+l)+b^-(h+l)+b^-p\le p+3b^-p+b^-h$, giving $\int[h(h+l)+b^-p]\le w_i+3b^-w_i+b^-j$. Add the transpose and use $w_i,z_i\le j$, $w_i+z_i\le2j-n_i$. The result is at most $2j-n_i+4n_i j$. More precisely $3b^-w_i\le3b^-j-3(b^-)^2$, and likewise for the column. Hence the sum is at most
$$
2j-n_i+4n_i j-1.5n_i^2\le(1+2n_i)j+j^2-(n_i-j)
$$
by $2n_i j-1.5n_i^2\le j^2$. Even dropping the negative internal product integral, $2(1+B')j^2\le[8(1+B')-3]j^2$. This proves the extra subtraction.

## 4. Improving the bounds

As $d_i-2ab=w_i+z_i-2j$,
$$
3d_i^2+f(a,b)\le 3\tau d_i+3a^2b^2-6d_i j+3(d_i)^-(\tau-w_i-z_i).
$$
For $j>0$ we claim
$$
K_i-6d_i+3(d_i)^-(\tau-w_i-z_i)/j\le -L,
$$
where
$$
L=2-2B'-\max\{7.5\tau+1.4H+.1A^2,\
4.2\tau+8H+1.56\tau^2,\
3\tau+9.2H\}.
$$
When $j=0$ there are no negative offsets and the term to charge is zero. We verify the bound by signs.

* If $d_i\ge0$, after removing $-2+2B'$ the left side is at most
  $$(4+2B')\tau+4B'ab+(1+4B')j+(6+6B')n_i.$$
  Use $d_i\le\tau+2ab-2j$ to obtain this bound. If one offset is negative, $j\ge(1-s_i)n_i$ implies $\tau\ge w_i+z_i\ge s_i+n_i\ge2n_i$. Thus in all cases here $n_i\le\tau/2$ and $ab\le A^2/4$, giving the first alternative.
* If $d_i<0$ and exactly one offset is negative, put $s=s_i$, $y=n_i$, $\rho=j/(1-s)$. Then $s<y\le\rho$ and $w_i+z_i=s+2j-(1-2s)y\ge s+\rho$. The excess above $-2+2B'$ is at most
  $$
  (4+2B')s+(9+8B')j+(2+4B'+8s)\rho
       +3(\rho-s)(\tau-s-\rho)/j.
  $$
  Since $3(\rho-s)/j\le3/(1-s)<4$, this is bounded by
  $$(4+2B')\tau+(7+10B')j+(6+2B')s\rho.$$
  Use $s\rho\le\tau^2/4$ for the second alternative.
* If both offsets are negative put $y=n_i/j\le2$. Now $w_i+z_i=(2-y)j-2ab$. The excess is at most
  $$
  (9+8B')j+(2+4B')yj+3y(\tau-2j+yj)
  +(6y-8)ab-2(1+B')(y-1)_+.
  $$
  Keep $ab$ fixed and use convexity separately on $[0,1]$ and $[1,2]$. At zero the bound is at most $9.8H$, which fits the second alternative since $H\le\tau$ by Section 3 and $A^2/2+(B')^2\le u$. At one it is at most $3\tau+(8+12B')H$. At two use $ab\le j^2$ to obtain $6\tau+14.6H+4H^2-2\le3\tau+9.2H$, since $H<.10$.

Use $\sum d_i=2u$ and $\sum a_i^2 b_i^2\le2A^4$. By Section 2,
$$
J_3+J_4-2(Q-D_2)\le\tau^2-D_2\le\tau^2.
$$
Alternatively $J_3+J_4\le 5\int_X pq$ where $X$ denotes the crossing edges. Fix the middle crossing edge, dropping the closing test. Expand $pq=(b_i+h)(a_k+k')$ with $k'$ the column hole degree. The linear terms cost at most $2AH$ by the degree cap one, and the product of hole degrees at most $H^2$ by extension to all pairs. Together with the crossing term in $P$, (1) and the lower bound on $T$, this gives
$$
LH\le 6\tau u+6A^4-(6-4u)u^2+
\min\{\tau^2+4AB'\tau,\ A^2\tau+10AH+5H^2\}.\tag{2}
$$

Here is the sequence of upper bounds for $(\tau/u,H/u)$, read across each line.
$$
\begin{aligned}
&(2.71,2.13),\ (2.45,1.27),\ (2,.88),\ (1.50,.45),\\
&(1.22,.20),\ (1.10,.093),\ (1.07,.065),\ (1.05,.045),\\
&(1.035,.033),\ (1.026,.024),\ (1.02,.019).
\end{aligned}
$$
For a pair $(a,b)$ use $A/u\le a/(1-a/22)$ and $B'/u\le a/(1-a/22)-1$. Divide (2) by $u$, use the upper bounds on the right and replace each remaining $u$ by $1/22$. On the left keep $y=H/u$ variable and make the same substitutions on the other variables in $yL$ for a lower bound. This is the minimum of three concave quadratics in $y$. For the next pair $(a',b')$ the lower bound exceeds the right side at $b'$ and $b$, so $y<b'$. Now use $\tau/u\le1+b'/(1-a/22)$. The [rational replay](../checks/twenty_two.py) checks every endpoint. In particular
$$u\le A\le1.08u,\quad B'\le.08u,\quad H\le.02u.$$

Let $\eta$ sum $(n_i-H_i)_+$ over groups with both offsets negative. Since groups with just one negative offset have $n_i\le H_i/(1-\tau)$,
$$N\le H/(1-\tau)+\eta,\qquad \sum K_iH_i\le-1.48H-2\eta.$$
For the latter inequality retain the extra subtraction in Section 3. Before that subtraction the coefficient is at most $-2+2B'+(10+2B')A+8AB'+(9+8B')H$ by dropping the nonpositive coefficient of $n_i$.

## 5. Choosing the new rectangles

Choose the two largest $s_i$, with labels $I,J$. Write $\delta$ for the sum of all other $s_i$, called the tail. The crossing mass involving the tail is at most $W=1.01\delta+2H$ by summing its incoming and outgoing masses. Put $M=2u+N=\sum s_i$. For either main group,
$$s_i\le u+1.1A\delta+1.30H.$$
If it has a negative offset then $s_i\le\tau\le u+H/(1-\tau)$. Otherwise, put $e=s_I-u$ and suppose $e>0$. Write $a_T,b_T$ for signed tail sums. Using $w_I+z_I\le\tau$ gives
$$e\le a_I b_I-a_J b_J+H-\sum_{\rm tail} a_i b_i.$$
The product difference equals $e(b_I+b_J)+b_I b_T+b_J a_T$. Since $b_I+b_J\le A$ and the mixed tail products cost at most $AN$, we get $(1-A)e\le A\delta+2AN+H$, as required.

Suppose $s_I\ge s_J$. As in the earlier comparison,
$$
\begin{aligned}
\sum_i d_i^2
&\le s_I^2+s_J(M-s_I)+N^2\\
&=M(M-\delta)/2+(s_I-s_J)(s_I-M/2)+N^2\\
&\le2u^2-u\delta+2uN+6H^2+A(1.1A\delta+1.30H)\\
&\le2u^2-.94u\delta+3.65uH+2u\eta.
\end{aligned}
$$

Take new offsets $a_I^*=b_J^*=t$, $b_I^*=a_J^*=u-t$ and zero elsewhere. Minimize the sum $E$ of decreases of the four main offsets on the grid $0\le t\le u$. With $p=a_I^+$, $q=b_J^+$, $c=u-a_J^+$ and $d'=u-b_I^+$, the objective is
$$(p-t)_++(q-t)_++(t-c)_++(t-d')_+.$$
It is minimized on the interval between the middle two breakpoints, which meets $[0,u]$ since $p,q\ge0$ and $c,d'\le u$. All endpoints are on the grid. The minimum equals
$$\max(0,p-c,p-d',q-c,q-d',p+q-c-d'),$$
as is seen by sorting the four breakpoints, or by summing the two largest minus $c+d'$. Hence
$$E\le\max(0,s_I-u,s_J-u,N)\le.055\delta+2H,\quad
K=\sum_i(|a_i-a_i^*|+|b_i-b_i^*|)=2(\delta+E)\le2.11\delta+4H.$$

Fill the new diagonal rectangles. The only crossings are the square $IJ$ of side $1-t$ and degree $u-t$, and the square $JI$ of side $1-u+t$ and degree $t$. These choices restore both degrees. Then $T^*=P^*+J_4^*$ by the exact counts in [Section 4 of the earlier proof](near-one.md#4-the-two-distinguished-groups). In particular $J_3^*=0$.

Discarding the tail cells and comparing the other two by outgoing totals costs
$$
\sum |x_{ik}-x_{ik}^*|\le2W+1.01K+H\le4.2\delta+9.1H.
$$
Along each segment of offsets $|a|+|b|\le A+2H\le1.04A$ and $|a|,|b|\le A$. Thus each partial derivative of $f$ has absolute value at most $6[(1.04A)^2+A^3]\le7A^2$. For the crossing term first change cell masses, then offsets. The latter costs at most $A^2 K$ before the factor four since each starred mass is at most $u$ and each relevant offset enters once. Consequently
$$
P-P^*\le-2.82u\delta+10.95uH+6u\eta+A^2(40.1\delta+81H).\tag{3}
$$

## 6. Retaining crossings and comparing traces

Resize the old $IJ,JI$ matrices by dropping surplus lines and adding empty ones. Each removed line corresponds to an increased offset, so their total mass is at most $K/2$. Their crossing degrees are at most $A$ plus their hole degrees. Resizing loses at most $G=AK/2+2H$ in edge mass. Trim edges incident with excessive lines until all lines are at or below target. Only target decreases contribute beyond the original hole degrees, so this loses at most $F=1.01E+2H$. Each deletion reduces the total excess by at least one edge in ordinary counts.

The new target mass is $u-\sum a_i^*b_i^*\le\tau+AK$. The remaining row deficiency is at most $W+G+F+AK$. In each square fill any missing edge between deficient endpoints. If none exists, take a deficient row and column $i,j$. Some row $k$ misses $j$ since its column target is below the side. That row is full and has a neighbor $l$ missed by $i$. Replace $kl$ by $il,kj$. This reduces deficiency by one ordinary edge while respecting all caps. Thus the total original edge mass lost from these two matrices is at most
$$R=W+2G+2F+AK\le1.35\delta+15H.$$

Call every old edge lost from the two matrices marked with weight one, and every crossing edge touching the tail marked with weight $1/2$. All other crossing edges have weight zero. Each lost four-crossing walk has total weight at least one, since a walk visiting a tail vertex has two steps there. The weighted degree on each line is at most $1/2$. For a main line of crossing degree $p$, its degree $p'$ to the other main group is at most $1-p$ by a single move. Thus its weighted degree is at most $p'+(p-p')/2\le1/2$.

For a crossing edge write $\omega$ for its weight. Counting four positions and dropping a closing edge gives
$$
J_4-J_4^*\le4\int_X \omega pq
\le 4[A^2(R+W/2)+AH+H^2].
$$
Expand $(A+h)(A+k)$, using the weighted degree cap in the two linear terms and extending the product to all pairs.

For three crossing steps, fix the position of the internal step and integrate over the middle crossing edge. When the latter touches the tail use $pq$. Otherwise the middle edge joins the two main groups. The two adjacent crossing steps must both reach a third group in the tail. Denote the row's crossing degree to the tail by $p_T$ and put $p_0=\min(p_T,A)$. Then $p_T\le p_0+h$. Over all middle edges together the terms involving hole degrees cost at most $2AH+H^2$, expanding $(A+h)(A+k)$ on the first set and $(p_0+h)(A+k)$ on the second. The constant parts cost at most $A^2W$ on the first set and on the second at most
$$A\int_{\rm main\ rows} p_0 p\le A^2(W+H)$$
using $p\le A+h$, $p_0\le A$ and $\int_{\rm main\ rows}p_0\le W$. In particular
$$J_3\le 4[2A^2(W+H)+2AH+H^2].$$

Section 2 gives $J_3-2(Q-D_2)\le J_3/2$. Combining (1), (3) and the last two walk estimates, using $6u\eta\le2\eta$, gives
$$
T-T^*\le[-2.82u+52A^2]\delta
+[10.95u-1.48+157A^2+8A+6H]H.
$$
Both coefficients are strictly negative at $0<u\le1/22$ by $A\le1.08u$, $H\le.02u$. Thus $\delta=H=0$. Every tail group then has no offsets and is complete, contradicting the initial stripping since $m\ge3$.

The nonempty remainder has side at least one, forcing $m=2$. It is connected since its side is below two. Complementation changes only the constant singular contribution in absolute value, proving the first formula and both directions of the classification. On side $d+r=2r+s$ we have $s/r\le1/21$. The [one-third theorem](Wanless-Third.pdf#page=1) applied there proves the second formula.

## Reproduction and limits

Run `make variable-shortfall` for the exact rational replay and [direct walk controls](../checks/rectangle_controls.py). The scalar checks apply throughout the stated interval. The small matrix controls test particular inequalities only. This is a mathematical proof for review. At $s=3$ it reduces the [finite calculation](shortfall-three.md) to $d<66$. The proof gives no sharp estimate for the best connected graph, and its comparison constants need further improvement to reach larger values of $s/d$.

# Complete components for remainders at least 27/28

[Earlier argument](near-one.md) · [Rational replay](../checks/twenty_eight.py) · [The one-third paper](Wanless-Third.pdf#page=8)

**Theorem for review.** Suppose $n=qd+r$, $q\ge2$ and $27/28\le r/d<1$. Every simple $d$-regular bipartite four-cycle maximizer on $n$ vertices per shore has exactly $q-1$ complete components. The remaining component is the bipartite complement of a degree-$r$ maximizer on side $d+r$. Every such choice maximizes.

Write $s=d-r$. The maximum ordinary fourth trace is
$$
\mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r)
=qd^4+r^4-s^4+\mathcal M(d,s).
$$
The second equality uses the one-third theorem. Our disconnection proof uses only the walk count on pp. 8–9 of that paper, including its diagonal estimate (2).

## 1. Finding the partition

Strip all complete components. The remainder still maximizes by additivity. Give each vertex mass $1/d$, including at every integration index. Put $u=s/d$, $v=1-u$ and write the remaining side as $m-u$. Suppose $m\ge3$. As in [the earlier argument](near-one.md), let $T$ be the fourth trace divided by $d^4$ and $D=m-u-T$. Use $m-2$ complete units and on side $1+v$ complement the union of a complete unit of side $v$ and a regular matrix of degree $v$ on side one. The constant singular value changes from $v$ to one, and a second singular value $v$ remains. Thus
$$T\ge m-1+v^4,\qquad D\le v-v^4\le D_0=27/28-(27/28)^4.$$

For row overlaps $p_{ij}$ write $D_i=\int_j p_{ij}(1-p_{ij})$, so $\int D_i=D$ by regularity. We have $p_{ij}(1-p_{ij})\le D_i+D_j$. Integrate the triangle inequality for $1-p$, half the symmetric difference distance, through a third row meeting a column common to $i,j$. On the right extend the column integrals to the respective whole neighborhoods.

Good rows have $D_i<1/9$. The others have total mass $B$. Split the ordered deficit integral into good-good, good-bad and bad-bad parts $X,Y,Z$, so
$$X+2Y+Z=D,\qquad Y+Z\ge B/9.$$
Initially $B\le9D_0<1$. For two bad rows repeat the triangle argument through good rows only. Each common column meets at least $1-B$ good mass. Integrating the two bad rows gives $(1-B)Z\le 2BY$. Hence
$$Y\ge Y_0=\frac{B(1-B)}{9(1+B)},\qquad
X\le X_0=D_0-\frac{2B}{9(1+B)},\qquad
B\le\frac{9D_0}{2-9D_0}<.814.$$

Good overlaps are below $1/3$ or above $2/3$. By the triangle inequality the high relation is transitive, giving classes. A good row in a class of mass $R$ satisfies
$$|R-1|\le\frac32\int_{j\,\mathrm{good}}p_{ij}(1-p_{ij})+\int_{j\,\mathrm{bad}}p_{ij}.$$
Indeed round the good overlaps to zero or one. Thus $R\ge R_0=5/6-B>0$ and, integrating within the class, $R\ge1-B-3X_0/(2R_0)$. For positive excess we can omit the bad integral since it only lowers $R-1$. Consequently $\sum(R-1)_+\le 3X/2$, using $R\ge1$ for such classes. The number of classes is at least $m-u-B-3D_0/2>m-1$.

Assign each column to a class giving its largest good neighbor mass. For a column with good masses $l_i$ totaling $L\ge1-B$, different-class pairs contribute at least $(2/3)L(L-\max l_i)$ to $X$, by writing $X$ as the integral of $1-p$ over ordered good neighbors of each column. The crossing mass at good rows satisfies $\tau_g\le 3X/[2(1-B)]$. Assign each bad row to the column group receiving its largest neighbor mass $l$. Its overlap with good row $j$ is at most $l+e_j$ where $e_j$ is that good row's crossing degree. Integrating $p(1-p)$ against good rows gives at least $(1-l)(1-B)-\tau_g$. The total crossing mass therefore satisfies
$$
\tau\le \frac{\tau_g+Y}{1-B}
\le F(B)=\frac{3X_0}{2(1-B)^2}+\frac{B}{9(1+B)}.
$$
For the last step use $X\le D_0-B/9-Y$ and the negative coefficient of $Y$ after substitution.

We record two scalar bounds on $[0,.814]$,
$$F(B)<.195,\qquad F(B)<1-B-3X_0/(2R_0).$$
For a direct check multiply the first gap by $(1+B)(1-B)^2$ and put $x=B-.6$. The polynomial has constant above $.000044$, linear coefficient between zero and $.001$, and the coefficient multiplying $x^2$ after grouping the cubic is above $.127$. For the second gap multiply by $(1+B)(1-B)^2R_0$ and put $x=B-.75$. The polynomial has constant above $.000147$, linear coefficient in $[-.001024,0]$, quadratic coefficient above $.081$, cubic coefficient in $[-1.007,0]$, quartic coefficient above one and leading coefficient one. Group powers four and five, then powers two and three, and use $-.75\le x\le.064$.

Each final row group has mass greater than $\tau$. For group masses $r_i,c_i$, outgoing and incoming edge masses $w_i,z_i$, we have $\tau\ge w_i+z_i\ge r_i+c_i-2r_ic_i$. If $r_i\le1/2$ the last expression is at least $r_i$, impossible. Then $c_i\le1/2$ would give a lower bound $1/2$, also impossible. Both sides are therefore at least $1-\tau$, using $z_i\ge c_i(1-r_i)$ when $c_i>1$ and the preceding inequality when $c_i\le1$, and transposing.

Set $p_i=(r_i+c_i)/2-1$, $t_i=(w_i+z_i)/2$, $l_i=(r_i-c_i)/2$. The internal hole mass is $p_i+p_i^2+t_i-l_i^2\ge0$. Since $t_i\le\tau/2$ and $p_i\ge-.195$, we get $p_i>-.11$ and $(-p_i)_+\le t_i/.89$. The number of groups is at most $m-u+\tau/.89<m+1$. Thus it is exactly $m$.

## 2. A smaller crossing mass

Minimize $\tau$ on integral partitions into $m$ matched groups with each side at least $1/2$. The size and hole bounds just proved still apply, using $r_i,c_i\ge1/2$ at the start. As $d\ge28$, single lines can move, so each sends at least as much to its own group as to any other.

Use the first display on [p. 9](Wanless-Third.pdf#page=9) with $m$ groups. It uses the walk count and single moves, with no smallness condition on $\tau$ in that display. In that notation $S=\sum t_i^2$, $L_2=\sum l_i^2$, $R_2\le S+L_2$, $D_2\ge0$. After using $R_2\le S+L_2$ the terms in that display outside $m-2\tau+3\tau^2$ are bounded by
$$
5S+L_2+\sum_i\left[p_i^3+(4p_i-p_i^2)t_i-(2+p_i-t_i)l_i^2
-p_i(P_i+R_i)-l_i(P_i-R_i)\right].
$$
The squared crossing degree integrals satisfy $P_i\le t_i+l_i$, $R_i\le t_i-l_i$. Thus
$$-l_i(P_i-R_i)\le |l_i|(t_i-|l_i|).$$
Combining the first line and the imbalance terms uses $2+p_i-t_i\ge1.79$ and $|l_i|t_i-1.79l_i^2\le.14t_i^2$. This gives
$$
T\le m-2\tau+3\tau^2+\sum_i\left[5.14t_i^2+p_i^3+(4p_i-p_i^2)t_i-p_i(P_i+R_i)\right].
$$
For $p_i=-y<0$ the last three terms cost at most $-2yt_i$. Since $.89y\le t_i\le\tau/2$,
$$5.14t_i^2-2yt_i\le 5.14t_i\tau/2-.89y\tau.$$
Indeed $5.14t_i(\tau/2-t_i)+2yt_i\ge1.78y(\tau/2-t_i)+1.78yt_i$.

Write $U=\sum(p_i)_+$ and let $b$ be the largest $t_i$ on a positive group, zero if absent. Since $\sum p_i=-u$, $U+u\le(\tau-b)/.89$. Thus $U^3\le.25\tau U$ as $\tau<.195$. We obtain
$$
T\le m-2\tau+5.57\tau^2-.89u\tau+(4b-.64\tau)U
\le m-2\tau+6.37\tau^2-2.57u\tau+.89u^2.
$$
For the second inequality bound the last product by $(.84\tau-.89u)^2/.89$, by completing the square in $b$ when its coefficient is positive.

Comparison with $m-1+v^4$ forces $\tau<2.55u$. Indeed $2\tau-6.37\tau^2+2.57u\tau-.89u^2-(1-v^4)$ is concave in $\tau$ and positive at $2.55u$ and $.195$. At the first endpoint divide by $u$ and use $u\le1/28$ in the negative terms. At the second drop the positive mixed term.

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
In particular $\tau\le.0911$, $A\le.101$, $B'\le.065$ and $H\le1.81u$.

Define
$$
P=m-4u+\sum_i [3d_i^2+f(a_i,b_i)]-4\sum_{ik}a_k b_i x_{ik},
\qquad f(a,b)=-6ab(a+b)+3a^2b^2.
$$
Let $J_3,J_4$ count trace walks with three and four crossing steps. We claim
$$T\le P+J_3+J_4+\sum_i K_i H_i,\tag{1}$$
where, suppressing the group index,
$$
K_i=-2+2B'+8d_i-8ab+2(1+B')(s_i+2n_i)+(9+8B')j.
$$
When both offsets are negative subtract also $2(1+B')(n_i/j-1)_+$ from this expression.

Here are the changes to the [walk estimate in Section 3](near-one.md#3-keeping-the-cubic-terms). Write $h,k$ for the internal hole degrees and $p=b+h,q=a+k$ for the crossing degrees. For a row set $l=\min(p,1-p)$. The single-move estimate there, with outside sizes at most $1+B'$, gives
$$\sum_{t\ne i} r_t p_t^2\le b\sum_{t\ne i}r_t p_t+(1+B')(hl+b^-p)$$
where $p_t$ is its crossing degree into group $t$. Together with the internal square term, the part after the linear term is charged by $(1+B')[h(h+l)+b^-p]$ before the factor two. Since $h+l\le\min(2h,1)+|b|$ and $b^-p\le b^-h$, adding the column version costs at most
$$(1+B')[(1+s_i+2n_i)j+4\int_{\rm holes}hk].$$
This uses $x+y\le1+xy$ on the two truncated values. The remaining terms are as in that proof. The coefficient from $-4rcj$, the linear terms and $2w_i z_i$ is $-4+8d_i-8ab$. The internal and opposite quadratic terms give $4j^2$. Combine the internal $-3\int_{\rm holes}hk$ before bounding this integral by $j^2$. This proves the displayed $K_i$.

For the extra subtraction when both offsets are negative, $h=p+b^-$, $h+l\le1+b^-$ and $l\le p$. Thus $\int[h(h+l)+b^-p]\le w_i+3b^-w_i+b^-j$. Add the transpose and use $w_i,z_i\le j$, $w_i+z_i\le2j-n_i$. The result is at most $2j-n_i+4n_i j$. More precisely $3b^-w_i\le3b^-j-3(b^-)^2$, and likewise for the column. Hence the sum is at most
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
\quad L=2-2B'-\max(4.15\tau+9.53H,\ 3\tau+11.79H).
$$
When $j=0$ there are no negative offsets, and the term to charge is zero.

* If $d_i\ge0$, after removing $-2+2B'$ the left side is at most
  $$(4+2B')\tau+4B'ab+(1+4B')j+(6+6B')n_i.$$
  Use $d_i\le\tau+2ab-2j$ to obtain this bound. Here $n_i\le j/(1-\tau)$ and $ab\le A^2/4$, so it fits the first alternative.
* If $d_i<0$ and exactly one offset is negative, $s_i\le\tau$, $n_i\le j/(1-s_i)$ and $w_i+z_i\ge s_i+j$. The excess above $-2+2B'$ is at most
  $$
  (4+2B')s_i+(9+8B')j+
  \frac{3(\tau-s_i)+(-1+4B'+8s_i)j}{1-s_i}.
  $$
  Since $4B'+8\tau<1$ and $3/(1-s_i)<4$, the first alternative again applies.
* If both are negative put $y=n_i/j$. The excess is at most
  $$ (9+8B')j+[(2+4B')j+3\tau]y-2(1+B')(y-1)_+.$$
  Its maximum occurs at one, giving the second alternative.

Use $\sum d_i=2u$ and $\sum a_i^2 b_i^2\le2A^4$. There are two estimates for $J_3+J_4-4\sum a_k b_i x_{ik}$. First, $J_3\le4\sum w_i z_i\le2\tau^2$ by fixing the internal step and choosing one incoming and one outgoing edge. Also $J_4\le\tau^2$ by opposite edges. Second, $J_3+J_4\le 5\int_X pq$ where $X$ now denotes the crossing edges. Fix the middle crossing edge, dropping the closing test. Expand $pq=(b_i+h)(a_k+k')$ with $k'$ the column hole degree. The linear terms cost at most $2AH$ by the degree cap one, and the product of hole degrees at most $H^2$ by extension to all pairs. Thus
$$
LH\le 6\tau u+6A^4-(6-4u)u^2+
\min\{3\tau^2+4AB'\tau,\ A^2\tau+10AH+5H^2\}.\tag{2}
$$

Here is the full sequence of upper bounds for $(\tau/u,H/u)$, read across each line.
$$
\begin{aligned}
&(2.55,1.81),\ (2.48,1.34),\ (2.11,1.01),\ (1.67,.62),\ (1.34,.32),\\
&(1.18,.17),\ (1.08,.08),\ (1.04,.04),\ (1.02,.02).
\end{aligned}
$$
For a pair $(a,b)$ use $A/u\le a/(1-a/28)$, $B'/u\le a/(1-a/28)-1$. Divide (2) by $u^2$, use the upper bounds and replace each remaining $u$ by $1/28$ to bound the right side above and $L$ below. This gives the next hole ratio, then use $\tau/u\le1+(H/u)/(1-a/28)$. The [rational replay](../checks/twenty_eight.py) checks every substitution. We have
$$u\le A\le1.07u,\quad B'\le.07u,\quad H\le.02u,\quad K_i\le-1.59.$$
For the last bound use $K_i\le-2+2B'+(10+2B')A+8AB'+(9+8B')H$, dropping the nonpositive coefficient of $n_i$.

## 5. Choosing the new rectangles

Choose the two largest $s_i$, with labels $I,J$. Write $\delta$ for the sum of all other $s_i$, called the tail. The crossing mass involving the tail is at most $W=1.01\delta+2H$ by summing its incoming and outgoing masses. Put $M=2u+N=\sum s_i$. For either main group,
$$s_i\le u+1.1A\delta+1.25H.$$
If it has a negative offset then $s_i\le\tau\le u+H/(1-\tau)$. Otherwise, put $e=s_I-u$ and suppose $e>0$. Write $a_T,b_T$ for signed tail sums. Using $w_I+z_I\le\tau$ gives
$$e\le a_I b_I-a_J b_J+H-\sum_{\rm tail} a_i b_i.$$
The product difference equals $e(b_I+b_J)+b_I b_T+b_J a_T$. Since $b_I+b_J\le A$ and the mixed tail products cost at most $AN$, we get $(1-A)e\le A\delta+2AN+H$, as required.

Suppose $s_I\ge s_J$. As in the earlier comparison,
$$
\begin{aligned}
\sum_i d_i^2
&\le s_I^2+s_J(M-s_I)+N^2\\
&=M(M-\delta)/2+(s_I-s_J)(s_I-M/2)+N^2\\
&\le2u^2-u\delta+4uH+6H^2+A(1.1A\delta+1.25H)\\
&\le2u^2-.95u\delta+5.5uH.
\end{aligned}
$$

Take new offsets $a_I^*=b_J^*=t$, $b_I^*=a_J^*=u-t$ and zero elsewhere. Minimize the sum $E$ of decreases of the four main offsets on the grid $0\le t\le u$. With $p=a_I^+$, $q=b_J^+$, $c=u-a_J^+$ and $d'=u-b_I^+$, the objective is
$$(p-t)_++(q-t)_++(t-c)_++(t-d')_+.$$
It is minimized on the interval between the middle two breakpoints, which meets $[0,u]$ since $p,q\ge0$ and $c,d'\le u$. All endpoints are on the grid. The minimum equals
$$\max(0,p-c,p-d',q-c,q-d',p+q-c-d'),$$
as is seen by sorting the four breakpoints, or by summing the two largest minus $c+d'$. Hence
$$E\le\max(0,s_I-u,s_J-u,N)\le.043\delta+2H,\quad
K=\sum_i(|a_i-a_i^*|+|b_i-b_i^*|)=2(\delta+E)\le2.09\delta+4H.$$

Fill the new diagonal rectangles. The only crossings are the square $IJ$ of side $1-t$ and degree $u-t$, and the square $JI$ of side $1-u+t$ and degree $t$. These choices restore both degrees. Then $T^*=P^*+J_4^*$ by the exact counts in [Section 4 of the earlier proof](near-one.md#4-the-two-distinguished-groups). In particular $J_3^*=0$.

Discarding the tail cells and comparing the other two by outgoing totals costs
$$
\sum |x_{ik}-x_{ik}^*|\le2W+1.01K+H\le4.2\delta+9.1H.
$$
Along each segment of offsets $|a|+|b|\le A+2H\le1.04A$ and $|a|,|b|\le A$. Thus each partial derivative of $f$ has absolute value at most $6[(1.04A)^2+A^3]\le7A^2$. For the crossing term first change cell masses, then offsets. The latter costs at most $A^2 K$ before the factor four since each starred mass is at most $u$ and each relevant offset enters once. Consequently
$$
P-P^*\le-2.85u\delta+16.5uH+A^2(40\delta+81H).\tag{3}
$$

## 6. Retaining crossings and comparing traces

Resize the old $IJ,JI$ matrices by dropping surplus lines and adding empty ones. Each removed line corresponds to an increased offset, so their total mass is at most $K/2$. Their crossing degrees are at most $A$ plus their hole degrees. Resizing loses at most $G=AK/2+2H$ in edge mass. Trim edges incident with excessive lines until all lines are at or below target. Only target decreases contribute beyond the original hole degrees, so this loses at most $F=1.01E+2H$. Each deletion reduces the total excess by at least one edge in ordinary counts.

The new target mass is $u-\sum a_i^*b_i^*\le\tau+AK$. The remaining row deficiency is at most $W+G+F+AK$. In each square fill any missing edge between deficient endpoints. If none exists, take a deficient row and column $i,j$. Some row $k$ misses $j$ since its column target is below the side. That row is full and has a neighbor $l$ missed by $i$. Replace $kl$ by $il,kj$. This reduces deficiency by one ordinary edge while respecting all caps. Thus the total original edge mass lost from these two matrices is at most
$$R=W+2G+2F+AK\le1.3\delta+15H.$$

For an old crossing edge set of mass $Y$, integrating $pq$ there costs at most $C(Y)=A^2Y+2AH+H^2$ by the same expansion as in Section 4. Every lost four-crossing walk contains an edge touching the tail or lost from the two matrices. Counting its possible positions gives
$$J_4-J_4^*\le4C(W+R).$$

For three crossing steps, fix the position of the internal step and integrate over the middle crossing edge. When the latter touches the tail use $pq$. Otherwise the middle edge joins the two main groups. The two adjacent crossing steps must both reach a third group in the tail. Denote the row's crossing degree to the tail by $p_T$ and put $p_0=\min(p_T,A)$. Then $p_T\le p_0+h$. Over all middle edges together the terms involving hole degrees cost at most $2AH+H^2$, expanding $(A+h)(A+k)$ on the first set and $(p_0+h)(A+k)$ on the second. The constant parts cost at most $A^2W$ on the first set and on the second at most
$$A\int_{\rm main\ rows} p_0 p\le A^2(W+H)$$
using $p\le A+h$, $p_0\le A$ and $\int_{\rm main\ rows}p_0\le W$. In particular
$$J_3\le 4[2A^2(W+H)+2AH+H^2].$$

Combining (1), (3) and the last two walk estimates gives
$$
T-T^*\le[-2.85u+58A^2]\delta
+[16.5u-1.59+173A^2+16A+8H]H.
$$
Both coefficients are strictly negative at $0<u\le1/28$ by $A\le1.07u$, $H\le.02u$. Thus $\delta=H=0$. Every tail group then has no offsets and is complete, contradicting the initial stripping since $m\ge3$.

The nonempty remainder has side at least one, forcing $m=2$. It is connected since its side is below two. Complementation changes only the constant singular contribution in absolute value, proving the first formula and both directions of the classification. On side $d+r=2r+s$ we have $s/r\le1/27$. The [one-third theorem](Wanless-Third.pdf#page=1) applied there proves the second formula.

## Scope and checks

Run `make variable-shortfall` to reproduce the rational inequalities and finite controls. The checks support the mathematical proof and do not formalize it. This improves the previous sufficient condition $d\ge100s$ to $d\ge28s$. In particular, at $s=3$ only $4\le d<84$ need separate treatment. The estimates here do not establish the sharp loss for connected graphs. To extend this method further one needs control of the first partition and a strict final comparison at larger $s/d$.

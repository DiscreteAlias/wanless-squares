# Coupling several deletions and the theorem five below a multiple

[Previous two-step criterion](joint-deficiency.md) · [Walk estimates](shortfall-four.md) · [First calculation](../checks/shortfall_five.cpp) · [Second calculation](../checks/five_replay.cpp) · [Controls](../checks/multi_controls.py) · [Verification](verification.md)

**Computer-assisted theorem for review.** Take integers $d\ge6$, $q\ge1$, $m=d-5$, $n=qd+m$. For simple $d$-regular bipartite graphs on $n$ vertices per shore the maximum number of four-cycles is
$$
\boxed{\frac{qd^4+m^4+R-nd(2d-1)}4},
\qquad R=625(\lfloor d/5\rfloor-1)+\rho_{d\bmod5},
\qquad (\rho_0,\ldots,\rho_4)=(0,5,34,99,260).
$$
The unique maximizing graph up to permutations on each shore is the recursive construction below. It has $q-1$ complete components and one component of side $2d-5$. Thus $b=2d-5$ and every maximizer is disconnected for $q\ge2$.

Section 1 gives a condition at arbitrary shortfall and any number of deletions. In the finite comparison even its one-line consequence at a subregular intermediate step changes the outcome. The supporting reductions and numerical premises are stated separately below.

## 1. Exact constraints for several deletions

Let $0<m<d$ and $s=d-m$. Start with a degree-$d$ matrix on side $Qd+m$. Specify its $Q$ successive diagonal squares of side $d$ and its remaining square $C$ of side $m$. All matrices are binary. Write $a_{ir}, b_{iz}$ for hole counts on row $r$ and column $z$ of diagonal square $i$. Their sums in that square are both $e_i$. In $C$ let $u_r,v_z$ be the hole counts. Also prescribe the **forward** counts at the moment of each deletion.

* Row $r$ of block $i$ sends $p_{ir}$ edges to columns of later blocks, including $C$.
* Column $z$ of block $i$ receives $q_{iz}$ edges from rows of later blocks, including $C$.

Require nonnegative integers $p_{ir}\le a_{ir}$ and $q_{iz}\le b_{iz}$. In the upper part of the block matrix the demands on destination columns are
$$
D_{jz}=b_{jz}-q_{jz}\quad(1\le j\le Q),\qquad D_{Q+1,z}=s+v_z .
$$
The lower part, transposed, has destination demands $a_{jr}-p_{jr}$ and $s+u_r$. Let $P_i(k)$ be the sum of the $k$ largest $p_{ir}$ of block $i$, with $P_i(0)=0$.

**Multi-deletion criterion.** A regular completion exists exactly when the supply and demand totals match in each part and, for every choice $0\le k_i\le d$ of integers,
$$
\boxed{\sum_{i=1}^Q P_i(k_i)
\ \le\ \sum_{j=1}^{Q+1}\sum_z
\min\left(D_{jz},\sum_{i<j}k_i\right)}
\tag{1}
$$
and the transposed inequalities hold for the $q$ lists. This tests the prescribed degrees. Requiring the diagonal squares to be heaviest is an additional condition.

**Proof.** Each selected row in block $i$ can contribute at most one to a given destination in a strictly later block. This proves necessity. For sufficiency join a source to rows with capacities $p_{ir}$, rows to each allowed column with capacity one, and columns to a sink with capacities $D_{jz}$. Fix the rows on the source side of a cut. Each column can be placed independently to pay the smaller of its demand and the number of selected earlier rows. The other cost is the supply of all unselected rows. Among row sets with the same $k_i$, selecting the largest supplies minimizes this cut. Thus every cut has capacity at least the full supply. Augment in unit steps, allowing reverse edges, until either the supply is met or the reachable vertices give a cut of smaller capacity. The latter is impossible, so an integral completion exists. Apply the same argument in the other direction. The two sets of allowed cells are disjoint and the stated margins fill each line to degree $d$.

Put $x_i=\sum_r p_{ir},\ y_i=\sum_z q_{iz},\ h_i=x_i+y_i-e_i$. Taking one row in block $i$ gives
$$
p_{ir}\le m+\sum_{j>i}(e_j-y_j),\qquad
q_{iz}\le m+\sum_{j>i}(e_j-x_j),
\tag{2}
$$
where the sums end at $Q$. Also, among any initial $k$ diagonal blocks the number of edges **between different blocks** is
$\sum_{j\le k}(2e_j-x_j-y_j)=\sum_{j\le k}(e_j-h_j)$.
In fact each such edge is charged at its later block. This is the adjustment needed when an intermediate deletion has consumed part of an earlier deficiency.

In particular write $e=e_Q,\ h=h_Q$. Since $x_Q,y_Q\ge h$, the two forward degrees in the **penultimate** step are at most
$$
K=\min(d,m+e-h).
\tag{3}
$$
At that step the row may already have missing degree. Only its forward count is capped by (3). Its hole count can be larger. The comparison uses (3), leaving the larger cuts of (1) available for further refinements.

## 2. Construction and reduction

Use $T(M)=\operatorname{tr}((MM^\top)^2)$. At degree $d$ this is $4C_4+nd(2d-1)$. Write $J_d$ for a complete block. For side $N=jk+a$ at degree $k$, $0\le a<k$, let $A(N,k)$ consist of $j$ complete blocks when $a=0$. Otherwise use
$$
(j-1)J_k\oplus\overline{J_a\oplus A(k,a)}.
$$
Complementation changes the trace by $(N-k)^4-k^4$ when complementing a regular degree-$k$ matrix on side $N$, since only the constant singular direction changes in absolute value. Thus the constructed trace satisfies
$F(N,k)=\lfloor N/k\rfloor k^4+F(k,N\bmod k)$ and $F(N,0)=0$. In particular
$F(d,m)-m^4=F(d,s)-s^4$ when $d=m+s$, by the recurrence on the larger of $m,s$ or direct equality. Evaluating at $s=5$ gives the displayed $R$. This is an attainable trace.

Strip all complete components of a maximizer. The remainder on side $Qd+m$ is optimal there by additivity. We prove $Q=1$.

* For $d=6,7$ use the [one-third theorem](Wanless-Third.pdf#page=1), and for $d\ge110$ use the [uniform theorem](twenty-two.md).
* At $8\le d\le109$ assume $Q\ge2$. The [fixed-shortfall bound](near-multiples.md) gives $Q\le18$. The [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur) implies every square of side $d$ has at least two holes, which persists after deleting lines.

Also run the comparison at $10\le d\le14$, $m=5$, $Q=2$ for the complementary problems in Section 6. In all inputs put
$$
H=sm,\qquad R=F(d,s)-s^4,\qquad D=md^3-m^4-R.
$$

Use [the deletion states and common slope](shortfall-four.md#2-earlier-deletions-at-a-common-slope). With $k$ deletions left, side $N=kd+m$ and deficiency $c=Nd-|M|$, let $S$ bound the accumulated trace removed beyond $(Q-k)d^4$. At this step delete a heaviest $d$ by $d$ block $B$ with $t$ holes, writing the other three blocks as $X,Y,C'$ in reading order. Let $x=|X|,\ y=|Y|,\ j=x+y-t$ and $E=T(M)-T(C')-d^4$. Then $c$ becomes $c+j$ and
$$
2\le t\le U=\left\lfloor\frac{D+S-d^2c}{Nd-c}\right\rfloor,\qquad
\max(-t,t-2c)\le j\le t.
$$
The upper limit uses $Nd^3-D-S\le T(M)\le(d^2-t)(Nd-c)$. The crossing counts are each between $\max(0,t-c)$ and $t$. The programs check positive denominators and $4U\le d^2$ when $U\ge2$. Hence $E$ is at most
$$
L(t,j)=\begin{cases}
\lfloor 2t(d^2+2t)j/d^2\rfloor& j\ge0,\\
2(d^2-t)j&j<0
\end{cases}
$$
by [quarter removal](quarter-removal.md).

## 3. Two intermediate estimates

The following bounds work before the terminal step for $d\ge3$ and $2\le t\le d^2/4$. Suppose $K$ is an upper bound on every forward degree at this deletion. Use $K=d$ if no extra information is available. Write $w=t+j$ and $B_0=2d(a+b)-4ab+\min(ab,t)$ at a hole with incident hole counts $a,b$.

**Kernel estimate.** Put $A=\min(t,d-1)$ if $j>0$ or $t>c$, and $A=\min(t,d)$ otherwise. Then
$$
E\le -4d^2t+2t^2+t[2d(A+1)-3A]+(2(d^2-t)-1)w .
\tag{4}
$$
In the first case both crossing matrices are nonempty. A line swap then bounds both maximum hole counts by $d-1$. In all cases $a,b\le A$ and $a+b\le t+1$. If $A=t$, use $ab\ge a+b-1$ in $B_0\le 2d(a+b)-3ab$. Otherwise maximize this last bilinear function on $[1,A]^2$. The corner $(A,1)$ attains the maximum since $3A\ge2d$. In the [crossing expansion](shortfall-two.md#3-counting-the-crossing-walks) the internal trace less $d^4$ is bounded by $-4d^2t+2t^2+\sum B_0$. At an edge of $X$ the additional term is twice the corresponding entry of $MM^\top M$ less the entry of $XX^\top X$. The first entry counts at most $d^2-t$ edges by padding neighborhoods and the second is at least one. Transpose for $Y$.

**Walk estimate.** For $1\le a,b\le d$, $a+b\le t+1$, set
$$
G_b(a)=\min(d-\max(\lceil t/d\rceil,b),t+1-a),
\quad W(a,b)=\max_{1\le g\le G_b(a)}
\{2(d-a)g+(2d-g)\min(a,K)-2a(g-b)_+\}.
$$
An empty range forbids this active corner. Let $V_0,V_1,V_2$ be the maxima of $B_0$, $B_0+W(a,b)$ and $B_0+W(a,b)+W(b,a)-4ab$ respectively. Then
$$
E\le -4d^2t+2t^2+w^2+
\left\lfloor\frac12\max_{z\in\{2\max(0,j),w\}}
\{(z-2j)V_0+2(w-z)V_1+zV_2\}\right\rfloor .
\tag{5}
$$

Indeed use the [summed reachable-hole correction](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges) on $X$ and its transpose on $Y$. On a crossing edge write $g$ for the degree at its exterior endpoint within $X$. A swap gives the first cap in $G_b(a)$ and $g-1\le t-a$ gives the second. With exterior side at least $d$, the two exterior terms for the row of forward degree $p$ cost at most $2p(d-g)+pg$. Use $p\le\min(a,K)$. Averaging over its holes gives the factor $\alpha=p/a$ on $W$. Similarly let $\beta$ be the column ratio. The mixed term costs at most $4xy-4\sum ab\alpha\beta$. Interpolate at the four corners in $\alpha,\beta$ and use $4xy\le w^2$. The two single-active maxima agree by transposition. Twice the double-active mass $z=2\sum\alpha\beta$ is in $[2\max(0,j),w]$ and the expression is affine there. This yields (5), without any integrality assumption on $z$.

## 4. The last two steps and a repair

**Reciprocal charges.** For any nonnegative integer $\nu$, subtract $\lfloor\nu/a\rfloor+\lfloor\nu/b\rfloor$ from $B_0$ at every hole of a block and add $2d\nu$ once to its score. Indeed a line containing $a>0$ holes pays at most $\nu$ across them. This limits the use of a maximizing pair of small hole counts across a block with many holes. Each price is used for a whole block.

**Regular first step for $Q=2$.** Write $c$ for the deficiency immediately before the last step. The first step had $c$ holes with forward degrees equal to its hole counts. For the final block keep the notation $e,h$ of Section 1 and put $f=c+h-H$, the number of holes in the remaining square $C$. Use
$$
K_1=\min(c,d-1,m+e-h),\qquad
G_1=\min\left(d-\lceil c/d\rceil,\max\{s+f,\min(e-h,d-\lceil h_+/m\rceil)\}\right).
$$
The first cap comes from (3) and swapping. For $G_1$ each first crossing degree at the other end is the shortage of that line in the next matrix. On a line through the final $d$-square this is at most $e-h$ by the shortage total on that part of its shore. It is also at most the maximum hole degree there, bounded by $d-\lceil h_+/m\rceil$ by swapping since the opposite crossing count is at least $h_+$. Exterior lines have shortage at most $s+f$. Swapping at the first step also gives $d-\lceil c/d\rceil$. If $G_1=0$ no first crossing is possible.

At a first hole with counts $a,b$ use
$$
W_1(a,b)=\max_{1\le g\le\min(G_1,d-b,c+1-a)}
\{(2d-a-\lambda)g+2\min(a(d-g),d^2-e)-2a(g-b)_+\}.
$$
In the exterior term of the [crossing expansion](shortfall-two.md#3-counting-the-crossing-walks), $(X(C')^\top C')_{iz}$ counts entries of $C'$ in the rectangle on the exterior neighbors of $z$ and the $X$-neighbors of $i$. It has at most $d-g$ rows and $a$ columns. Padding it to a $d$-square in $C'$ bounds the count by $d^2-e$. This proves the extra minimum. The remaining terms are as in (5), with forward degree $a$ and the [second-moment price](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges) $\lambda$.

For $P(c,G)=cG-r(G-r)$, $r=c\bmod G$, use the upper score
$$
c(-4d^2+6c)+2\lambda P(c,G_1)+2d\nu+
c\max_{a,b}\{B_0+W_1(a,b)+W_1(b,a)-4ab-\lfloor\nu/a\rfloor-\lfloor\nu/b\rfloor\}.
\tag{6}
$$
Here $t=c$, $1\le a,b\le K_1$ and $a+b\le c+1$. Indeed both crossing counts equal $c$, both interpolation ratios are one and the two second moments are at most $P(c,G_1)$ each by filling to capacity. Minimize over $\lambda\in\{0,\lfloor d/2\rfloor,d,2d\}$ and $\nu\in\{0,d,\lfloor3d/2\rfloor,2d,4d,6d\}$.

**Repair after any number of deletions.** Let the current matrix $M$ have side $d+m$, degrees at most $d$, deficiency $0\le c\le d$, and heaviest $d$-square missing $e$ entries. There is a $d$-regular matrix on the same side with trace at least
$$
T(M)+B(c,e),\qquad
B(c,e)=c\big[4(d-c)+1-4((d-1)^2-e+2(c-1))_+\big].
\tag{7}
$$

If some deficient row and deficient column miss each other, join them. Otherwise choose a deficient row $i$ and column $j$. Choose a row $k$ missing $j$, possible since $j$ is deficient. Then $k$ is full. It has a neighbor $\ell$ missed by $i$ since its degree exceeds that of $i$. The column $\ell$ is full as well. Replace $k\ell$ by $i\ell,kj$. Each operation reduces the deficiency by one on each shore and leaves all other degrees unchanged.

After $u<c$ operations a $d$-square has at most $d^2-e+2u$ entries. The deleted edge, if any, has full endpoints. Its neighborhood rectangle has side $d$ and contains $2d-1$ edges on the two incident lines. Every other edge there gives a square through the deleted edge, so the loss is at most $((d-1)^2-e+2u)_+$. For arbitrary binary $M$,
$$
T(M)=4C_4(M)+2\sum_v\binom{\deg(v)}2+|M|
$$
with both shores in the sum. The two increased degrees were each at least $d-c$, and the edge total rises by one. Taking $u\le c-1$ proves (7). For $c=0$ leave the matrix unchanged.

If an upper score $S'$ for the preceding deletions is strictly below $B(c,e)$, the repaired matrix together with $Q-1$ complete components beats the original maximizer. This comparison can exclude a profile even if the repair loses some trace.

## 5. Finite comparison

Run `make shortfall-five`. The [summary](../checks/five-scores.txt) covers $Q=2$ separately and $3\le Q\le18$ as a group. There are 209 rows for 1,739 inputs counting multiplicities, or 1,738 distinct triples. The inner and outer lists both contain $(d,s,Q)=(10,5,2)$. The following tests are necessary for a surviving maximizer.

1. At each allowed starting quotient initialize the first step with $j=t$ using the minimum of $L(t,t)$ and the two [first-step evaluations](shortfall-three.md#2-deletion-states). Keep the largest upper score for each $(k,c)$. A larger upper score can only expand the allowed transitions. For the intermediate steps at $d\le29$, enumerate all $t,j$ of Section 2 and add the least of $L(t,j)$, (4) and (5), initially with $K=d$. Save the states just before the penultimate step. At $d\ge30$ use the cheaper [common-slope propagation](shortfall-four.md#2-earlier-deletions-at-a-common-slope), adding $L(U,j)$ for $\max(-U,2-2c,-c)\le j\le U$.
2. Follow the [four-below terminal comparison](shortfall-four.md#5-integer-certificate) through its coarse test. In detail, enumerate $h\ge\max(-U,H-c)$ through $U$, $0\le f=c+h-H\le m^2$, with
$$
\max(2,|h|,\lceil c/(Q_{\max}-1)\rceil)\le e\le\min(U,h+2c).
$$
Use $S_e=\min(S,L(e,c))$. All earlier blocks have at most $e$ holes and the common slope bounds their total score even for negative increments. Require the kernel bound again, then $S_e+L(e,h)\ge R+P_f$ for
$$P_f=\max\{f(2m^2-f),f(4m^2-2m(f+1)+f)\}.$$
Use the [moving partition](shortfall-three.md#4-letting-the-final-two-groups-move) when its guard holds and then the coarse walk estimate $E_0$ of the four-below comparison. The moving bound includes the last square. The coarse test requires $S_e+E_0\ge R+P_f$. The programs may reject an interval using an upper endpoint for nondecreasing upper scores, relaxing the moving conditions to that interval.
3. At a surviving singleton with $Q\ge3$, $d\le29$, recompute just the penultimate step from the saved states with (3). Keep the maximum for the required output deficiency $c$. For $Q=2$ use (6). Take the smaller of $S_e$ and the resulting bound, denoted $S'$. At larger degrees no singleton reaches this stage. Require
$$
S'+E_0\ge R+P_f,\qquad
e((d+m)d-c)\le D+S'-d^2c,\qquad
S'\ge B(c,e)\ \text{ if }c\le d.
$$
4. Apply the [priced terminal bound](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges) with the same four $\lambda$ prices, also allowing the reciprocal charge of Section 4 at $\nu\in\{0,d,2d,3d,4d,6d,8d,12d\}$. Here $t=e$. In each corner require $a+b\le e+1$. The first program groups the two maximum hole degrees into ranges. Use the largest endpoints for allowable $a,b$, and the smallest endpoints for the swap caps on exterior degrees, retaining $g\le d-b$ and its transpose. These are upper bounds for the whole range. Stop at the first strictly negative excess, or split the longer interval. Only use nonzero $\nu$ at singletons. The second program uses an initial bound on the full range and then scans individual degree pairs as necessary. In all cases the bound plus $S'$ must reach $R+P_f$ to survive. **None do.**

| Test | Inner | Outer $Q=2$ | Outer $3\le Q\le18$ |
|---|---:|---:|---:|
| Groups | 5 | 102 | 102 |
| Reached Step 3 | 599 | 8,296 | 3,436 |
| Excluded by repair after the other Step 3 tests | 0 | 1,457 | 569 |
| Reached Step 4 | 52 | 3,198 | 1,708 |
| Unresolved | 0 | 0 | 0 |

**Regression for (3).** At $d=13,s=5,Q\ge3$ suppress only the return of the support limit to the penultimate deletion. Two comparisons survive, each with $e=h=x=y=39$ and both maximum hole degrees equal to 3. The terminal support bound is $K=8$.

| $c$ | $f$ | Prior without (3) | Prior with (3) | Excess without (3) |
|---:|---:|---:|---:|---:|
| 19 | 18 | 460 | −653 | +33 |
| 20 | 19 | 522 | −532 | +76 |

The control requires these two surviving comparisons. They are upper bounds in a relaxation. Realizability of the separate maxima has not been assumed. The two programs compare all 12,331 Step 3 rows byte for byte, including the prior and updated scores. They use different first and moving evaluations, different orders of enumerating the changes in deficiency, and different final comparisons. Both use the same mathematical estimates. The [small checks](../checks/multi_controls.py) compare (1) with all $2^{18}$ assignments of one direction for block sizes $2,2,2,1$. They check all allowed first repairs on 8,456 small matrices and the traces and complete components of 117 constructions.

## 6. Equality and scope

Thus $Q=1$. Side $d+m<2d$ forces the remainder to be connected. Complementing leaves degree $m$ on side $2m+5$.

* For $m=1,5$ the side is divisible by $m$. The maximum trace $Nm^3$ on side $N$ requires a complete neighborhood rectangle at every edge, giving just complete components. For $m=2,3$ use the [one-below theorem](one-below.md) on sides 9 and 11. For $m=4$ use the one-third theorem at side 13 and the unique matching on side 5 after complementation.
* At $m=6,7,8,9$ the shortfall is $1,2,3,4$, respectively. Use the [one](one-below.md), [two](shortfall-two.md), [three](shortfall-three.md) and [four](shortfall-four.md) results.
* At $10\le m\le14$ the inner comparisons exclude a residual of quotient two with no complete block. For $m\ge15$ use the one-third theorem with remainder five.

For $m>5$ this leaves a complete $m$-block and a degree-$m$ matrix on side $m+5=d$. Complement there to degree five. Every degree-five input is classified by divisibility or the shortfall-one through shortfall-four results. All steps are reversible, giving exactly $A(n,d)$ up to independent permutations.

**Corollary for degrees through ten.** At every $1\le d\le10$ and every $n\ge d$ the same construction $A(n,d)$ is the unique maximizer up to relabeling, with trace $F(n,d)$. Induct on degree. Divisibility gives the base case and zero remainders. For $0<r<d$, the shortfalls one through five and $3r\le d$ cover everything except $(d,r)=(10,4)$, covered by the [paired transfer at $2/5$](paired-transfer.md). For $q\ge2$ the relevant theorem gives $q-1$ complete blocks. For $q=1$ no block is required. Complement the remaining side $d+r$ to degree $r$ and use induction. In the recursive construction at degree $r$ on this side the first complete block can be separated, giving $J_r\oplus A(d,r)$ as required.

The proof at shortfall five uses the one-third, fixed-shortfall and near-multiple arguments and the earlier shortfalls. The corollary also uses the paired transfer. These results do not depend on the missing historical numerical certificates. They are mathematical arguments with finite checks, pending external review. Only the separate degree-six result is formalized here. For general varying shortfall the bounds $b<3d$, $b<2d$ and the sharp connected loss remain open. The [six-below proof](shortfall-six.md) carries an exterior edge-count restriction into the penultimate step. A remaining question is whether carrying several nonzero $k_i$ in (1) controls the trace of a long deletion sequence uniformly.

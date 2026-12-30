# Six below a multiple and all degrees through sixteen

[Multi-deletion criterion](multi-deletion.md) · [Schedules](../checks/shortfall_six.cpp) · [Comparison](../checks/multi_deletion.hpp) · [Second check of the final rows](../checks/six_detail.cpp) · [Verification](verification.md)

**Computer-assisted theorem for review.** Suppose $d\ge7$, $q\ge1$, $m=d-6$ and $n=qd+m$ are integers. For simple $d$-regular bipartite graphs on $n$ vertices per shore,
$$
\boxed{\max C_4=\frac{qd^4+m^4+R-nd(2d-1)}4},\qquad
R=1296(\lfloor d/6\rfloor-1)+\rho_{d\bmod6},\qquad
(\rho_0,\ldots,\rho_5)=(0,6,48,162,288,630).
$$
The unique optimizer up to independent permutations of the shores is the [recursive construction](multi-deletion.md#2-construction-and-reduction) $A(n,d)$. It has $q-1$ complete $d$-blocks and one connected component of side $2d-6$. Thus $b=2d-6$ and every optimizer is disconnected for $q\ge2$.

The argument also classifies the optimizer at **every order through degree 16**. In particular the degree 6 statement and the shortfall 6 statement concern different parameters. The [Lean proof](degree-six.md) treats degree 6.

## 1. Returning the next square's density to the current deletion

Use ordinary counts, with $T(M)=\operatorname{tr}((MM^\top)^2)$. At degree $d$ and side $n$, $T=4C_4+nd(2d-1)$. The construction has trace
$$
F(n,d)=\lfloor n/d\rfloor d^4+F(d,n\bmod d),\qquad F(n,0)=0.
$$
In particular $F(d,d-s)-(d-s)^4=F(d,s)-s^4$ by complement symmetry of the recurrence. Substituting $s=6$ gives the displayed trace and shows attainability.

Here is a general bound for two consecutive deletions from a possibly subregular matrix. Use the [intermediate walk estimate (5)](multi-deletion.md#3-two-intermediate-estimates). With degrees at most $d$, delete a heaviest square of side $d$ and call the remaining matrix $N$. Write the full matrix as
$$
M=\begin{pmatrix}B&X\\Y&N\end{pmatrix}.
$$
Suppose $N$ has side at least $d$ and every $d$-square in it has at least $L$ holes. At an edge $iz$ of $X$ let $p$ be the row degree and $g$ the column degree in $X$. Then
$$
(XN^\top N)_{iz}\le\min\{p(d-g),d^2-L\}.
\tag{1}
$$
Indeed the entry counts the ones in $N$ between neighbors of column $z$ in $N$ and neighbors of row $i$ in $X$. The resulting rectangle has at most $d-g$ rows and $p$ columns. Pad it to a $d$-square in $N$. The same argument holds for $Y$.

At an incident hole with row and column hole counts $a,b$, suppose $p\le K$ and put $P=\min(a,K)$. The line expression in (5) can therefore be replaced by
$$
W_L(a,b)=\max_g
\{2(d-a)g+Pg+2\min(P(d-g),d^2-L)-2a(g-b)_+\}.
\tag{2}
$$
The range of $g$ is unchanged, and the code scans every allowed integer when $L>0$. The positive terms are nondecreasing in $p$ before replacing it by $P$. Averaging over row holes retains the actual ratio $p/a$. In particular (1) does not suppose $p=a$ or assume that previously deleted lines meet only the final block.

The [regular two-step evaluation](multi-deletion.md#4-the-last-two-steps-and-a-repair) already uses (1) at its first deletion. The extension here puts (2) inside the recursion for an intermediate step with existing deficiencies, including negative increments.

## 2. What remains when there are two deletions

Suppose a regular input has two deletions. For the final $d$-square let $e$ be the hole count, $x\ge y$ the forward counts after transposition and $h=x+y-e$. Write $c$ for the deficiency just before this deletion, $s=d-m$ and $f=c+h-sm$ for the number of holes in the terminal $m$-square $C$. At the first step use
$$
K_{\mathrm{first}}=\min(c,d-1,m+e-y)
\tag{3}
$$
in place of $\min(c,d-1,m+e-h)$ in [formula (6)](multi-deletion.md#4-the-last-two-steps-and-a-repair). This follows immediately from the two one-line cuts in the [multi-deletion criterion](multi-deletion.md#1-exact-constraints-for-several-deletions) since $y\le x$. Keep the original $h$ in the opposite-end cap $G_1$. Apply this only after fixing $x,y$. The earlier upper score used outside the split remains valid.

**A small-square bound.** If the row degrees of $C$ are $r_1\le\cdots\le r_m$, codegrees are at most the smaller incident degree. Consequently
$$
T(C)\le \sum_{i=1}^m(2(m-i)+1)r_i^2.
\tag{4}
$$
The coefficient counts the ordered pairs with smaller index $i$, including the diagonal. Equality is possible for nested rows at any prescribed row degrees. For $m\le6$ maximize the right side over sorted integer lists in $[0,m]$ with sum $m^2-f$ and take the smaller of this trace bound and the previous one. No assumptions on column degrees are needed.

This matters at $d=16,m=6,c=15,e=h=53,f=8$. Both maximum hole degrees of the final $d$-square are four. The old excess is $+261$ and the additional moment prices below leave $+28$ with the old loss. There are 28 ones in $C$. The largest value of (4) is 724, attained at $(3,5,5,5,5,5)$, against the previous upper bound $28^2=784$. The resulting comparison is $-32$. This is a direct treatment of the input at $3/8$. It does not need an earlier interval comparison.

## 3. Finite proof of disconnection

Strip every complete component from a maximizer. The residual side is $Qd+m$, $Q\ge1$, and the residual is itself optimal. We prove $Q=1$. At $7\le d\le9$ use the [one-third theorem](Wanless-Third.pdf#page=1) and at $d\ge132$ the [uniform theorem](twenty-two.md). Otherwise assume $Q\ge2$ and use the [fixed-shortfall bound](near-multiples.md) to obtain $Q\le22$. The [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur) implies every $d$-square has at least two holes. This persists after deleting lines.

The following is the full schedule. In any comparison the input target is $Qd^4+m^4+F(d,d-m)-(d-m)^4$, the trace of the construction at those parameters. The extra inputs likewise test for a maximizer with no complete block, so the same one-hole exclusion applies.

| Input | Degrees and remainders | Residual quotient | Distinct triples |
|---|---|---|---:|
| Outer | $10\le d\le131,\ m=d-6$ | $2\le Q\le22$ | 2,562 |
| Small degrees | $1\le d\le16,\ d/3<m\le d-7$ | $2\le Q\le d-1$ | 172 |
| Additional inner | $d=17,\ m=6$ | $Q=2$ | 1 |

For the small degrees we may assume $Q\le d-1$ by the [quadratic bound](uniform-components.md), since $Qd+m<.97d^2$. These are 14 pairs $(d,m)$. All the inner cases $(d,6,2)$ for $12\le d\le16$ occur in the first two rows.

**Comparison procedure.** Follow [Sections 2–5 of the multi-deletion proof](multi-deletion.md#2-construction-and-reduction) with the following changes. Keep quotient 2 separate. Pool equal states with the same remaining quotient and deficiency for the larger quotients as before.

1. Apply the intermediate estimates at degrees up to 36 and the cheaper propagation at degrees at least 37. Every preterminal step checks the quarter hypothesis before signed quarter removal. Use the same common-slope test and moving estimates at the last deletion whenever permitted.
2. The final kernel limit $U$ can exceed $d^2/4$. For any interval of possible final hole counts with upper endpoint $u$ satisfying $4u>d^2$, use just the accumulated score $S$ and omit the final signed removal test. Resume both tests on a smaller interval only if $4u\le d^2$. The moving comparison uses [its own guard](shortfall-three.md#4-letting-the-final-two-groups-move). The direct crossing expansion, charging, swap, support and repair estimates need no quarter hypothesis at this last step. The three affected states have $Q=2,c=2$ and $(d,U)=(15,57),(16,66),(17,74)$.
3. Use the [coarse and priced terminal bounds](multi-deletion.md#5-finite-comparison), including the unmodified support step and repair. In particular the coarse tests retain the old small-square loss. In the final priced test an unresolved singleton specifies $e,h,f,x$ and both maximum hole degrees of the $d$-square. Retain all such comparisons for the next step.
4. For $Q=2$, apply (3) and, if $m\le6$, (4). Keep the old terminal upper bound and also allow the two additional second-moment prices $\lfloor d/4\rfloor,\lfloor3d/4\rfloor$ with the same reciprocal charges. Each price applies to the entire terminal block. The primary calculation can stop as soon as a strict comparison is reached.
5. For $Q\ge3$ every remaining singleton has $e\ge\lfloor d^2/6\rfloor$, checked explicitly. Recompute the penultimate step from the saved states with (2) at $L=\lfloor d^2/6\rfloor,K=d$. This lower bound is valid for every $d$-square in the matrix still to be processed, since its heaviest has $e$ holes. No earlier history was selected using this extra restriction. Take the smaller prior score and require it plus the previous terminal score, after loss, to reach the target. All comparisons are strict in the opposite direction.

| Calculation | Count |
|---|---:|
| Summary rows | 273 |
| Moving comparisons | 11,702,738 |
| After the coarse test | 221,414 |
| Excluded by repair after the other preliminary tests | 12,142 |
| Inputs to the priced test | 127,209 |
| Remaining at $Q=2$ before Step 4 | 13 |
| Remaining at $Q\ge3$ before Step 5 | 200 |
| Remaining after both steps | 0 |

For instance, $d=16,m=10,c=43,e=61,h=57,x=60,y=58$ leaves $+266$ before Step 4. The first support falls from 14 to 13, lowering the prior score from 4,456 to 4,241. Including the additional prices gives $-29$. At $d=27,m=21,c=26,e=152,h=100,x=126$ a group with $Q\ge3$ has old prior $-1970$ and excess $+460$. Step 5 reduces the prior to $-4321$, giving $-1891$.

The [213 retained rows](../checks/six-below-detail.txt) are numerical obstructions to the preceding estimates. They make no assertion of a realizing graph. Among the 200 multi-step rows, degrees 26, 27, 28 and 29 contribute 15, 61, 99 and 25 respectively. In all 200, $m+e-h\ge d$, so merely returning the support limit in the five-below argument gives no improvement. The edge-count bound (1) closes these rows.

## 4. Equality and the small degrees

Once $Q=1$, the remaining side $d+m<2d$ forces connectedness. Complement the remaining component to degree $m$ on side $2m+6$.

* For $m\le6$ use the classification through degree six. This also follows by induction from divisibility and shortfalls one through five, since at those degrees every positive remainder has shortfall at most five.
* For $7\le m\le11$ the shortfall on side $2m+6$ is $m-6$, covered by the theorems for shortfalls [one](one-below.md), [two](shortfall-two.md), [three](shortfall-three.md), [four](shortfall-four.md) and [five](multi-deletion.md).
* For $12\le m\le17$ the inner comparisons give a complete block at degree $m$ and side $2m+6$ by excluding a block-free residual of quotient two. These comparisons were made directly with the constructed lower bound. They do not assume the theorem being proved.
* For $m\ge18$ apply the one-third theorem with remainder six.

When $m>6$ remove one complete $m$-block. The remaining side $m+6=d$ complements to degree six. Its maximizer is classified as above. Reversing the complements gives exactly $A(n,d)$ and proves the equality statement, including $q=1$.

**All orders at degrees through sixteen.** For $1\le d\le16$ and $n\ge d$, the maximum trace is $F(n,d)$, with equality exactly at $A(n,d)$ up to permutations of each shore. Induct on degree. At a multiple of $d$, equality in $T\le nd^3$ forces a complete neighborhood rectangle at every edge, hence only complete components. This includes the base case. At a positive remainder use the one-third theorem, the six shortfall results or the small-degree row of Section 3. These cases cover every remainder and force $q-1$ complete components when $q\ge2$. At $q=1$ take the entire matrix as the residual. Complementing on side $d+r$ reduces the remaining problem to degree $r<d$. Induction gives $A(d+r,r)=J_r\oplus A(d,r)$. This proves both optimality and uniqueness.

## 5. Evidence and limits

Run `make shortfall-six`. The [first calculation](../checks/multi_deletion.hpp) covers the full schedule and must reproduce the [summary](../checks/six-below.txt) and detailed rows exactly. The [second calculation](../checks/six_detail.cpp) starts from the parameters of the 213 retained rows. It independently recomputes the original excess, earlier scores and improved estimates, propagating minimum required trace through the multi-step histories. It finds a maximum final excess of $-29$ on this list. This number is specific to the retained comparisons. The second check starts with a supplied list. The [schedule control](../checks/six_below.py) tests all 2,735 parameter triples and checks the construction directly on small examples.

**Independent generation of the list.** Run `make shortfall-six-audit`. The [alternate enumeration](../checks/six_enumeration.cpp) takes no tables as input. It reconstructs the schedule from $d$ and the possible remainders, computes the construction trace by Euclidean descent and uses the separate arithmetic in [the alternate five-below calculation](../checks/multi_replay.hpp). The [half-plane implementation](../checks/four_audit/moved.hpp) evaluates the moving bound on both orientations. The program checks intervals of 64, 16 and 4 consecutive hole counts where possible and then checks individual counts. It loops over the smaller forward total $y$ first and splits both maximum-degree ranges at once.

The [comparison](../checks/check_six_enumeration.py) runs afterwards. For every group it requires identical counts after the coarse test, at strict repair and on entry to the priced test. It also requires agreement on the retained parameters, prior score and uncorrected excess of all 213 rows, including any multiplicities. The updated score in the last column belongs to the separate detailed check. These are computational cross-checks of shared mathematical estimates.

These arguments require external mathematical review. The small-degree result above uses the one-third proof, the component bounds and the shortfall proofs. It has no dependency on the missing historical interval certificates. Neither the threshold $d^2/6$ nor the range of surviving degrees has been established at varying shortfall. The general bounds $b<3d$, $b<2d$ and the sharp connected loss remain open. A next step is to retain (1) across several adjacent deletions while allowing different lower bounds on the heaviest-square hole counts.

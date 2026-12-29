# An exact recurrence for the connected maximum at every remainder

[Underlying common-neighbor bound](component-deficit.md) · [Finite checks](../checks/connected_period.py) · [Interval results](intervals.md)

**Theorem for review.** Let $S_k(n,d)$ be the largest number of unoriented four-cycles in a simple $d$-regular bipartite graph with $n$ vertices per shore and exactly $k$ components. In particular $S_1$ is the connected maximum. For $d\ge3$ set

$$
P_d=\binom{d}{2}^2-(d-1)^2,\qquad
H_d=\frac{9d^5}{40(d-2)}.
$$

For $k\ge1$ and **every remainder**, if $n-(k-1)d\ge H_d$ then

$$\boxed{S_k(n,d)=S_k(n-d,d)+P_d.} \tag{1}$$

Every larger optimizer can be obtained from a smaller optimizer by inserting a copy of $K_{d,d}$ with one edge removed into an edge lying in no four-cycle. Every smaller optimizer has such an edge, and every such insertion works. Thus for fixed $d,k$, the function $S_k(n,d)-\lfloor n/d\rfloor P_d$ is eventually periodic with period $d$. The threshold is sufficient and can be far from necessary.

For example at $d=3$ the connected recurrence adds five squares when the side increases by three, certified here for the larger side $n\ge55$. In general, for $k=1$ the loss relative to the unrestricted maximum increases by exactly $(d-1)^2$ under the same step. Indeed the [large-order bound](component-deficit.md#an-explicit-reduction-for-every-remainder) forces a complete component in an unrestricted optimizer, so that maximum increases by $\binom{d}{2}^2$. This also gives the loss increment for every $k$ in (1).

This proof uses direct counting. It requires no sampling, interval argument or assumption of the general square conjecture. It reduces a fixed degree and component count to finitely many initial orders, leaving those initial maxima to be determined.

## 1. The obstruction to removing a block

Call a selected set of $d$ rows and $d$ columns inducing exactly $d^2-1$ edges a block in this note. Its deficient row has one edge to the outside, called the outgoing edge, and its deficient column has one incoming edge. Every boundary edge is in zero squares. A cycle using one must also use the other, and the internal path between the deficient vertices has length at least three. The block itself contributes precisely $P_d$ squares.

Write $A\to B$ when the outgoing edge of one block enters another. All blocks are disjoint for $d\ge3$ as shown below. Suppose $A\to B$ and delete $B$. Join the deficient row of $A$ to the external target of the outgoing edge of $B$. There is no parallel edge since that row had all its other edges inside $A$, and if the target is in $A$ it is precisely the missing corner. The replacement keeps the number of components because the connected block $B$ with its two boundary edges is replaced by a single edge between the same external endpoints.

* If $B$ does not point back to $A$, the new edge is on the boundary of $A$ and creates no square. The decrease in score is $P_d$.
* If $B\to A$, the pair constituted a whole component. The shortcut completes $A$ and creates $(d-1)^2$ squares there. The decrease is $P_d-(d-1)^2$.

This is why we seek adjacent blocks. For a single isolated block the external endpoints could already be joined, as in the discussion of deficiencies in [Sharp, p. 15](earlier/Wanless-Sharp.pdf#page=15).

Conversely, replace any edge $xy$ by a fresh block, joining $x$ to the deficient column and the deficient row to $y$. This preserves regularity, simplicity and the component count. The increase is exactly $P_d$ less the number of squares on $xy$ before the edit.

## 2. A stronger inequality in the absence of adjacency

Let $b$ count rows outside complete components and $\Phi=\operatorname{tr}((AA^\top)^2)$ for the biadjacency matrix $A$. We prove

$$\boxed{\text{no adjacent blocks}\quad\Longrightarrow\quad nd^3-\Phi\ge(4d-6)b.} \tag{2}$$

Relative to the [common-neighbor theorem](component-deficit.md#the-common-neighbor-inequality) this gains $(2-4/d)b$. The increase is essential in forcing a removable pair.

Delete the complete components, which contribute zero deficit. Use $t_{ij}=|N(i)\cap N(j)|$ and sum $t_{ij}(d-t_{ij})$ over ordered row pairs as in that proof. A large class consists of $d-1$ identical rows. Its $d$ columns have one further incident row each, and distinct large classes have disjoint column sets. For such a class let the positive parts $s_i$ count how many of these columns meet each further row. They sum to $d$.

The partition $(d-1,1)$ gives exactly a block, pairing the class with the row that receives $d-1$ columns. Conversely every block arises in this way from its full rows. A paired row is a singleton and cannot serve two classes since $2(d-1)>d$. This proves disjointness, including for $d=3$. Call the remaining large classes unpaired.

Put $D=4d-6$. Write $h$ for the number of large classes, $S$ for the set of all further rows, and $u_i$ for the number of columns of $i\in S$ in any large neighborhood. With $R$ the number of remaining rows, $\sum_{i\in S}u_i=dh$ gives

$$b=dh+\sum_{i\in S}(1-u_i/d)+R.$$

We account for $D$ times each term on the right.

**Rows outside the large classes.** The remaining rows contribute at least $DR$ by the concentration argument in the common-neighbor proof. The further rows, omitting all pairs involving large classes, contribute at least $(d-1)(d-u_i)$ apiece. This covers $D(1-u_i/d)$ since $d(d-1)\ge D$.

**Paired classes.** Counting both orientations, the pairs involving one large class contribute $2(d-1)(d^2-\sum_i s_i^2)$. For a paired class this is $4(d-1)^2$, short of $dD$ by $2(d-2)$. Follow its one outgoing edge.

* If it ends outside all large neighborhoods, the paired row has $u_i=d-1$. Its single remaining column meets $d-1$ other rows outside large classes, and each of these overlaps is exactly one. The other columns of this row meet only large-class rows besides itself. Thus the earlier estimate $d-1$ for its remaining directed contribution can be replaced by $(d-1)^2$. The extra $(d-1)(d-2)$ covers the shortage.
* Otherwise the edge must enter an unpaired large neighborhood, by the absence of adjacency. Charge its shortage to that class.

**Unpaired classes.** Each part is at most $d-2$. If no charge arrives then $\sum_i s_i^2\le d(d-2)$, giving at least $4d(d-1)>dD$. If a charge arrives, at least one part equals one because the sending row has just one edge outside its block. The remaining parts sum to $d-1$ and are at most $d-2$. Hence $\sum_i s_i^2\le(d-2)^2+2$, also valid at $d=3$. The contribution is at least

$$2(d-1)[d^2-(d-2)^2-2]\ \ge\ dD+2d(d-2).$$

This covers its own allocation and at most $d$ incoming shortages of size $2(d-2)$. Every shortage has been accounted for once. This proves (2).

## 3. Forcing an adjacent pair

Write $n=qd+r$, $0\le r<d$, and $m=n-(k-1)d$. Assume $m\ge H_d-d$, which implies $m>2d$ and $q>k$ since $H_d>3d$. Since at most $k-1$ components can be complete, $b\ge m$. Put $T_0=4(d-1)^2/d$.

Start with $k-1$ complete components. On the remaining side $m$ take the construction from the [explicit reduction](component-deficit.md#an-explicit-reduction-for-every-remainder). Its deficit is below $9d^4/20$ and it consists of $\lfloor m/d\rfloor$ components. Join those components cyclically, deleting one edge in each. This costs at most $(d-1)^2$ squares per deleted edge. The construction is connected on that part because regular bipartite components of degree at least two have no bridges. The whole graph now has exactly $k$ components. Any maximizer subject to this constraint has

$$nd^3-\Phi<9d^4/20+T_0(m-r),$$

since the number of joined components is exactly $(m-r)/d$. If $r>0$ then

$$(2-4/d)m+T_0r\ge(2-4/d)(H_d-d)+T_0>9d^4/20$$

by $(2-4/d)H_d=9d^4/20$ and $T_0>2(d-2)$. If $r=0$ use the all-complete starting graph, whose deficit is zero before joining. In this case the final deficit is at most $T_0m$. In either case $nd^3-\Phi<(4d-6)m$, so (2) forces an adjacent pair.

When $n-(k-1)d\ge H_d$ this applies at both $n$ and $n-d$. Deleting one of a pair in a larger winner loses at most $P_d$ squares. In the smaller winner insert a fresh block on a boundary edge to gain exactly $P_d$. These two inequalities prove (1). They exclude a reciprocal pair in a larger winner because its deletion would lose strictly less. Every remaining deletion leads to a smaller winner, with the new edge on zero squares. Section 1 proves the converse and the insertion criterion.

At $d=2$ every connected component is an even cycle. For $n>2k$ the optimum with exactly $k$ components is $k-1$, attained by $k-1$ four-cycles and one longer cycle. Thus the numerical recurrence has increment zero for $n\ge2k+3$. At $n=2k$ the score is $k$. Blocks can overlap at degree two, which is why the counting proof starts at three.

## 4. A sharper question for small orders

Let $E(n,d)$ be the ordinary four-cycle count of the Euclidean construction. Its trace is given by $F(n,0)=0$ and $F(n,d)=\lfloor n/d\rfloor d^4+F(d,n\bmod d)$. Subtract $nd(2d-1)$ and divide by four. This score is attained by repeatedly removing complete blocks and complementing the residual. These operations preserve the trace comparison by additivity and complementation.

**Open question.** For $d\ge2$ and $q=\lfloor n/d\rfloor\ge2$, is it always true that

$$E(n,d)-S_1(n,d)\ge(q-1)(d-1)^2\ ?$$

The [one-below result](one-below.md) establishes the unrestricted maximum at $r=d-1$. The proposed connected inequality is stronger.

The coefficient would be sharp. For $r=d-1$, the last component of the construction has side $2d-1$. With groups of sizes $d,d-1$ it consists of the matching on the first diagonal block, the two full off-diagonal blocks and an empty second diagonal block. Each matching edge lies in zero squares. Join this component and the $q-1$ complete components cyclically, using such a matching edge and one edge from each complete component. No new square crosses a complete block with one corner removed. The resulting connected example has exactly the proposed loss.

For $d\ge3$ it suffices to test this question at $2d\le n<H_d$. A counterexample at $n\ge H_d$ has a connected winner with an adjacent pair by section 3. It cannot be reciprocal since $n>2d$. Deleting a block decreases the square count of that particular graph by $P_d$ and the Euclidean score by $\binom{d}{2}^2$, leaving a counterexample one step smaller. This is a finite reduction **per degree**. It does not settle the universal inequality.

## Checks

Run `make connected-period` for the [finite controls](../checks/connected_period.py). They use the ordering argument in [the component calculation](component-deficit.md#verification) and detect blocks from actual sets of rows. The checks cover 13,675 ordered representatives with $2\le d\le n\le8$, allowing repeated isomorphism types. They test (2), the bypass rules and the open inequality on connected inputs in its domain. Separate tests cover 280 pairs of contractions and insertions, insertions into complete blocks and 209 direct constructions at $r=d-1$. These calculations are consistency checks. They do not supply the general proofs or resolve the open question.

### Independent connected search

Run `make connected-small` with g++ for a [second finite test](../checks/connected_small.cpp), also included in `make intervals`. The connected maxima, in increasing order of $n$, are as follows.

| Degree | Sides | Maximum squares | Euclidean score minus maximum |
|---|---|---|---|
| 3 | 6 through 11 | 10, 10, 11, 15, 15, 16 | 8, 5, 4, 12, 9, 8 |
| 4 | 8 through 11 | 54, 52, 54, 63 | 18, 14, 12, 9 |

Fix the largest overlap $c$ of two distinct row indices and put a pair realizing it first. Reorder columns to place the common ones, then those belonging only to the first row, then those belonging only to the second, in increasing bit positions. The first mask is the least possible. The second is the least mask with at most $c$ ones in the first row's support. Subsequent rows can therefore be sorted starting at that mask. Within columns still tied on the prefix, the same ordering restriction as in the earlier enumeration applies. A connected graph in this range cannot have $d$ identical rows.

At any step the future masks sum to the sum of remaining column demands weighted by their bit values. Every future mask is at least the preceding mask and uses at least one bit at or above its highest bit. The search discards a branch violating either necessary condition. For a completed array,

$$4C_4=nd(d-1)(c-1)-2\sum_{i<j}t_{ij}(c-t_{ij})$$

since $\sum_{i<j}t_{ij}=nd(d-1)/2$. Every summand is nonnegative. Discard a prefix if this upper bound using only known summands cannot beat the current connected record. All updates to that record require a separate reachability test. This method agrees with the Python search at their common sizes. The table tests the question in section 4 without assuming an unrestricted optimizer.

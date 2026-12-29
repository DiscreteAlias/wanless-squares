# A quadratic bound for the noncomplete part

[Previous bound](component-deficit.md) · [Checks](../checks/uniform_components.py) · [Verification guide](verification.md)

**Theorem for review.** In a simple $d$-regular bipartite graph with $n$ vertices per shore maximizing the number of four-cycles, let $b$ count the vertices on one shore outside copies of $K_{d,d}$. For all $1\le d\le n$ and **every** remainder,

$$\boxed{b<\frac{97}{100}d^2.} \tag{1}$$

The previous estimate was of order $d^3$. The proof here needs no interval certificates. For instance, at degree 20 it suffices to consider sides below 388 after removing complete components, compared with the previous threshold above 997. One can use the smaller of the two bounds and round down in the required residue class.

The desired reduction to quotient two would require $b<3d$. The full complete-component assertion is equivalent to $b<2d$. Deleting complete components of an optimizer leaves an optimizer at its new order, by additivity. Thus whenever a complete component is guaranteed at all orders above a given threshold, strip repeatedly until below that threshold.

## 1. Pooling two blocks

Take two disjoint sets of $d$ rows and two disjoint sets of $d$ columns, paired into blocks $U,V$. Suppose their positive hole counts $p,q$ satisfy $p+q\le d-1$. A hole is a missing entry in a block. Call a line active if it contains a hole. Each line has as many edges outside its block as holes in it.

**Claim.** If at most one edge runs between the blocks, the graph can be improved at the same degrees and order.

**Zero edges.** Place all active rows together in a single block, and do the same with all active columns. There is room since each hole activates just one line on each shore. Pad these groups to size $d$ with full lines. Retain both old hole patterns in this block, using their original active lines. Fill every other entry in the block, make the other block complete, and put no edges between the two blocks. All edges involving the exterior of the union stay on their original vertices.

The internal gain is exactly $pq$ squares. Each pattern destroys the same number of squares in a full block as before. A square destroyed by both must use a hole from each at opposite corners. Each such pair gives one distinct square, since the other two corners are filled.

Here and below, a square with a single exterior column and three interior vertices is counted by a pair of rows adjacent to that column and a common interior neighbor of the rows. Within an original block that common-neighbor count is unchanged, since the two sets of holes keep the same union size. For different blocks the count can only increase. The transpose handles a single exterior row. With one exterior row and one exterior column the required interior edge, if present before, joins active vertices and is retained. All other mixed squares use only unchanged edges. This proves strict improvement.

**One edge.** Interchange names if necessary to write it as $ij$ from a row of $U$ to a column of $V$. Pick a hole $iv$ in $U$ and a hole $wj$ in $V$. Remove $ij$, fill those two holes, pool the remaining patterns as above, and open the single new hole $wv$ in the pooled block. Include **all originally active** lines in that block, even if temporarily full. The final sums are correct. Row $i$ and column $j$ each need one fewer hole, while row $w$ and column $v$ have exchanged one hole for another. In the new graph $ij$ is an ordinary filled entry of the pooled block.

No square internal to the union used the unique crossing. Filling $iv$ in its old block gains at least $(d-1)(d-p)$ squares. Of the $(d-1)^2$ possibilities each other hole spoils at most $d-1$. Likewise filling $wj$ gains at least $(d-1)(d-q)$. Pooling adds $(p-1)(q-1)$, and opening $wv$ loses at most $(d-1)^2$. The net internal gain is at least

$$(d-1)(d+1-p-q)+(p-1)(q-1)\ge 2(d-1).$$

For a single exterior column consider the row pairs again. Pairs from different blocks used to have at most one common interior column. Now they have at least $d-p-q\ge1$ whenever both rows have an exterior edge. Within $U$ the common-neighbor count cannot fall. Within $V$ only pairs $w,t$ can lose a neighbor, by losing $v$ without gaining $j$. This requires $tj$ to be a hole, and the loss is at most one per common exterior column. Summing even the entire exterior degree of each such $t$ costs at most $q$. The transpose costs at most $p$ more. The other mixed squares are preserved since all old interior edges between originally active vertices survive, including $ij$. The gain is strict.

## 2. Counting holes from edges

Remove the complete components. Write $A$ for the residual matrix, assume it is nonempty, and for an edge $ij$ let $h_{ij}$ count holes in $N(j)\times N(i)$. Then

$$D=bd^3-\operatorname{tr}((AA^\top)^2)=\sum_{ij\in E}h_{ij}<\frac9{20}d^4. \tag{2}$$

Indeed $d^2-h_{ij}=(AA^\top A)_{ij}$. The strict upper bound follows from the [explicit construction](component-deficit.md#an-explicit-reduction-for-every-remainder).

Put $k=\lfloor(d-1)/2\rfloor$. Take **all** $d$ by $d$ blocks with at most $k$ holes. Distinct such blocks are disjoint on both shores. To see this, let the overlaps be $d-s$ rows and $d-t$ columns. In each common row the union of the column sets requires at least $t$ holes. In each common column the analogous count is $s$. Holes in the intersection may count twice, exactly as in the sum of the two hole counts. Thus this sum is at least

$$t(d-s)+s(d-t).$$

This is at least $d$ except for $(s,t)=(0,0),(d,d)$. For $0<s<d$ minimize the linear function of $t$ at an endpoint, and the other cases follow directly.

Let there be $m$ blocks. Each has a positive number $e$ of holes. By Section 1 each pair has at least **two** edges between its blocks. Counting all $2e$ boundary edges of one block gives $e\ge m-1$. Every edge whose row lies outside all the blocks has $h_{ij}\ge k+1\ge(d+1)/2$, since otherwise its neighborhood block would contain that row.

## 3. A bound on all edges out of one block

For one of the blocks let $p_i,q_j$ be its row and column hole counts, and $P,Q$ the corresponding sums of squares. Let $g_z$ count edges from block rows into an exterior column $z$, and $\ell_w$ edges from an exterior row $w$ into block columns. Write $G=\sum_z g_z^2$ and $L=\sum_w\ell_w^2$. The three simple graphs of holes, outgoing edges and incoming edges each have $e$ edges. Counting pairs of distinct edges sharing an endpoint gives

$$P+Q,\ P+G,\ Q+L\ \le e^2+e$$

separately. We claim

$$\sum_{i\ {\rm in\ block},\ j\in N(i)}h_{ij}
 \ \ge\ 4e[d^2-d-(d+1)e]\ \ge\ 2(d-1)^2 e. \tag{3}$$

For each internal edge $ij$ count holes in three disjoint parts of $N(j)\times N(i)$.

* With both endpoints internal, start with $e$. A hole in row $a$ is lost from this count when $aj$ is missing. Summing over $ij$ costs at most $dP$, since each of the $p_a$ holes of row $a$ excludes at most $d$ choices of $ij$ for each of $p_a$ missing columns $j$. Similarly the column exclusions cost at most $dQ$. The contribution is at least $e(d^2-e)-d(P+Q)$.
* With row exterior and column internal there are $q_j(d-p_i)$ positions. Subtract at most $\sum_{w\ {\rm exterior},\ wj\in E}\ell_w$ occupied ones. Summing gives at least $d^2e-dQ-e^2-dL$, since $\sum_{ij\ {\rm internal\ edge}}p_i q_j\le e^2$.
* The other orientation gives at least $d^2e-dP-e^2-dG$.

Together these give $3d^2e-3e^2-d(2P+2Q+G+L)\ge 3e[d^2-d-(d+1)e]$. For each outgoing edge $iz$, count only exterior rows and interior columns. These contribute at least $(d-g_z)(d-p_i)-e$ holes. Summing gives at least $d^2e-d(G+P)-e^2\ge e[d^2-d-(d+1)e]$. This proves the first bound in (3), and $e\le(d-1)/2$ gives the second.

## 4. Finishing the estimate

By row disjointness, (2) and (3) give

$$\frac9{20}d^4>D\ge \frac{d(d+1)}2(b-md)+2(d-1)^2m(m-1).$$

For $d\ge7$ put $u=1/d$. Completing the square in $m$ gives

$$
\frac{b}{d^2}<
\frac{9}{10(1+u)}+\frac{1+u}{16(1-u)^2}
 +\frac u2+\frac{u^2(1-u)^2}{1+u}.
$$

The right side is convex on $[0,1/7]$. For the last term the second derivative is $6u-6+8/(1+u)^3$, decreasing and positive there. The other terms are convex by differentiation. The endpoint values are $77/80$ and $239371/246960$, both below $97/100$. For $2\le d\le6$, the [earlier estimate](component-deficit.md#an-explicit-reduction-for-every-remainder) gives $b<9d^5/[80(d-1)^2]$. Taking the largest integer strictly below this gives respectively $3,6,12,21,34$, sufficient in each case. For $d=1$ every component is complete.

## 5. Checks

Run `make uniform-components`. The [direct check](../checks/uniform_components.py) verifies the scalar endpoints and tests the edit on 1,092 examples in each case. It uses two prescribed blocks and a third block as an exterior, varying the number of holes, their concentration, and the wiring for $3\le d\le14$. It recomputes line sums, four-cycles by row pairs and edge deficits from neighborhoods. Mixed square counts can fall in the one-edge case, which is why the proof budgets for losses. The tests cover particular constructions. The inequalities above are the proof for arbitrary graphs.

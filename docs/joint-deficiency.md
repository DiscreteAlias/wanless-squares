# Coupling deficiencies across two deletions

[Integer replay](../checks/joint_deficiency.py) · [Original obstruction](shortfall-three.md#8-what-still-fails-for-varying-shortfall) · [Verification](verification.md)

**Computer-assisted theorem for review.** For integers $q\ge1$, $n=9q+5$, the maximum number of four-cycles in a simple 9-regular bipartite graph on $n$ vertices per shore is
$$
\boxed{\frac{6561q+885-153n}{4}}.
$$
Every maximizer consists of $q-1$ complete 9-blocks and the bipartite complement on side 14 of the [degree-five maximizer at side 14](one-below.md). This determines it up to independent permutations of the shores. The side outside complete components is $b=14$. In particular every maximizer is disconnected for $q\ge2$.

The method starts with two consecutive deletions. A missing degree left by the first one has to occur on a specific line of the second matrix. Sections 1–2 apply at variable degree and shortfall. Section 3 gives a second estimate using just the last deletion. Section 4 uses these results at $(d,s)=(9,4)$.

## 1. The joint constraints

Write $m=d-s$ with $0<s<d$. Consider a binary matrix $M$ of side $d+m$ with all degrees at most $d$. Split off a $d$ by $d$ square $B$, leaving the $m$ by $m$ square $C$,
$$
M=\begin{pmatrix}B&X\\Y&C\end{pmatrix}.
$$
Let $e,f$ be the numbers of holes in $B,C$, respectively. Put $x=|X|,\ y=|Y|,\ h=x+y-e$, counting ones. Let $\gamma_z,\delta_w$ be the column and row shortages in $M$ from degree $d$. Each vector sums to $c=(d+m)d-|M|=sm+f-h$.

* The first $d$ columns have total shortage $e-y$, and the first $d$ rows have total shortage $e-x$. At most $m+e-y$ columns and $m+e-x$ rows can have positive shortage.
* On exterior columns let $g_z$ be the degree in $X$, and on exterior rows let $\ell_w$ be the degree in $Y$. For the hole counts $v_z,u_w$ in the corresponding lines of $C$,
$$
\gamma_z+g_z=s+v_z,\qquad \delta_w+\ell_w=s+u_w.
$$
For **any** sets $J,I$ of exterior columns and rows this gives
$$
\boxed{\sum_{z\in J}(\gamma_z+g_z)+\sum_{w\in I}(\delta_w+\ell_w)
\le s(|J|+|I|)+f+\min(f,|I||J|).}
$$
Indeed the two sets of lines meet at most $f$ holes in their union, and only holes in $I\times J$ can be counted twice.

Suppose $M$ is what remains after deleting the first square $B_1$ from a regular matrix of degree $d$. The crossing matrix from the first rows to the remaining columns has column sums **exactly** $\gamma$. The crossing matrix from the remaining rows to the first columns has row sums **exactly** $\delta$. In particular $B_1$ has $c$ holes. For a deletion from a matrix with pre-existing shortages the new crossing degrees are bounded above by these vectors.

**Exact condition for joining the two matrices at regular degree.** Given $B_1$ and $M$ as above, let $a_i,b_j$ be the row and column hole counts of $B_1$, each list sorted in decreasing order. A regular completion with the two prescribed diagonal matrices exists precisely when the lists sum to $c$ on each shore and, for each $1\le k\le d$,
$$
\sum_{i\le k}a_i\le\sum_z\min(k,\gamma_z),
\qquad
\sum_{j\le k}b_j\le\sum_w\min(k,\delta_w).
$$
Here the sums on the right include **all** lines of $M$. This criterion concerns degree feasibility alone. Heaviest-square choices impose further constraints.

For the first crossing matrix use a network from the source to the $d$ first rows with capacities $a_i$, then unit edges to all remaining columns and edges of capacity $\gamma_z$ to the sink. If $k$ rows lie on the source side of a cut, its minimum capacity over choices of columns is the total demand of the other rows plus $\sum_z\min(k,\gamma_z)$. The largest $k$ demands give the most restrictive cut. Starting with zero flow, augment by one on any residual source-to-sink path, allowing cancellation along reverse edges. When none exists the reachable set gives a cut of capacity equal to the flow, since outgoing edges are full and incoming ones empty. Thus the inequalities give an integral flow of value $c$. Necessity also follows by counting the edges from those $k$ rows. Repeat independently for the other crossing matrix, transposed.

For example, combine the two prefix tests at $k,l$ by bounding the internal shortages by their totals and using the joint inequality on $J,I$. This yields
$$
\begin{aligned}
\sum_{i\le k}a_i+\sum_{j\le l}b_j
&\le 2e-x-y+k(m-|J|)+l(m-|I|)\\
&\quad+s(|J|+|I|)+f+\min(f,|I||J|)-\sum_J g_z-\sum_I\ell_w.
\end{aligned}
$$
This version keeps the terminal crossing degrees without enumerating the two shortage vectors.

## 2. A bound on the first trace conditioned on the last square

Suppose both deletions start with a heaviest $d$ by $d$ square in the current matrix. Take the regular first step above, with $c>0$. Assume $h=e$ at the last step. Since $x,y\le e$, both equal $e$. Therefore every deficient line is exterior. Write $A,B'$ for the maximum row and column hole counts in $B_1$. Each first row with $a$ holes sends $a$ edges to distinct deficient columns, and likewise for columns. Hence
$$
\lceil c/d\rceil\le A,B'\le\min(m,d-1),\qquad A+B'\le c+1.
$$
The last bound counts the union of the two lines. For each hole, pair it with one crossing edge on its row and one on its column, using each edge once. Their opposite endpoint degrees $g,l$ in the first crossing matrices obey
$$
\begin{aligned}
1\le g&\le\min(d-B',c+1-a),\\
1\le l&\le\min(d-A,c+1-b),\\
g+l&\le2s+f+1 .
\end{aligned}
$$
Here $a,b$ are the incident hole counts. The first two bounds follow by swapping a line into $B_1$ and by counting two intersecting lines in each crossing matrix. The last is the singleton case of Section 1 with the nonnegative terminal crossing degrees dropped.

Use $T(M)=\operatorname{tr}((MM^\top)^2)$ and measure each deletion by the removed trace less $d^4$. An upper bound on this first score is
$$
\boxed{
\max_{A,B'}\ \min_{t\in\{0,2\}}\ \max_{a,b,g,l}
c\left[-4d^2+6c+4d(a+b)+(2t-7)ab+
(2d-(3+t)a)g+(2d-(3+t)b)l\right].
}
$$
Use the displayed ranges and $1\le a\le A,\ 1\le b\le B'$. To verify the formula, use the [crossing expansion](shortfall-two.md#3-counting-the-crossing-walks) with the exterior degree bound $d-g$ and its transpose. The internal contribution is at most $-4d^2c+2c^2+\sum(2d(a+b)-3ab)$, summing over holes. Both mixed terms together cost at most $4c^2-4\sum ab$. For the row contribution the remaining terms cost at most
$$
2(d-a)g+2a(d-g)+ag-tag+tab=2da+(2d-(3+t)a)g+tab
$$
per pairing after summation, and similarly on columns. The slack correction uses a **single** $t$ throughout the block. Summing and bounding by $c$ times the largest summand gives the formula. It uses no whole-line substitutions.

## 3. Concentration across terminal lines

There is a second way to exclude profiles with $h=e>0$. Here $p=a$ for the row crossing degree at each terminal hole. Fix the terminal maximum row and column hole counts $A_0,B_0$ and one price $t$ in the [original-square estimate](shortfall-three.md#3-keeping-the-original-squares). The part depending on the exterior degree $g$ in an $X$ edge is
$$
W_a(g)=2(d-a)g+2a\min(m,d-g)+ag-tag .
$$
Let $G=d-B_0>0$. If $2d-(3+t)A_0\ge\lambda\ge0$, both slopes of $W_a$ are at least $\lambda$. When the line estimate uses $G$ for every row, it can therefore be reduced in total by at least
$$
\lambda\sum_z g_z(G-g_z)\ \ge\ \lambda r(G-r),\qquad r=e\bmod G.
$$
Indeed each line of degree $g_z$ is used $g_z$ times. The sum of squares at total $e$ and cap $G$ is largest by filling lines to capacity and leaving at most one partial line. Moving one unit from a smaller positive entry to a larger unsaturated one proves this. Apply the transpose separately. If a line has a tighter cap, one can first relax it to $G$ before making the deduction. The saving applies to the estimate evaluated at that price and those maxima.

## 4. Exact comparison at degree nine

Set $d=9,\ s=4,\ m=5$. By the [one-below theorem](one-below.md) the degree-five optimum on side 14 has trace $2\cdot5^4+4^4+4=1510$ and is unique up to permutations. Complementation replaces the constant singular value 5 by 9, preserving the other singular values. Adjoining $q-1$ complete blocks gives attainable trace $q9^4+885$.

Remove all complete components of any maximizer. The remainder is optimal at its own side $Qd+m$, and $1\le Q\le14$ by the [fixed-shortfall bound](near-multiples.md). Suppose $Q\ge2$. By [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur), every $d$ by $d$ square has at least two holes.

Apply [Sections 2–3 of the previous comparison](shortfall-three.md#2-deletion-states) with $H=20,\ R=260,\ D=2760$. Start with a regular matrix. Use the two first-step threshold bounds, the signed quarter-removal bound for intermediate steps and the original-square bound $E_0$ for the last step, intersecting with quarter removal. The program checks the quarter hypothesis before use. It omits the moving-group test, whose strict size guard fails since $e+h+2c=e-h+2(H+f)\ge40$. Write $S$ for the accumulated upper score before the last step and $P(f)$ for the trace loss bound there. To attain the construction requires $S+E_0-P(f)-R\ge0$.

The [integer replay](../checks/joint_deficiency.py) enumerates all $2\le Q\le14$. Exactly seven profiles remain. All have $e=h=17,\ f=c-3,\ E_0=493$.

| $Q$ | $c$ | $S$ | $P(f)$ | Old excess | Excess using Section 2 alone | Excess using Section 3 alone |
|---|---|---|---|---|---|---|
| 2 | 8 | 8 | 225 | 16 | −176 | −154 |
| 2 | 9 | 63 | 264 | 32 | −85 | −138 |
| 2 | 13 | 260 | 400 | 93 | −50 | −77 |
| 3 | 8 | 8 | 225 | 16 | — | −154 |
| 3 | 9 | 63 | 264 | 32 | — | −138 |
| 3 | 10 | 87 | 301 | 19 | — | −151 |
| 3 | 11 | 112 | 336 | 9 | — | −161 |

**Which constraints matter at $Q=2$?** The entries below evaluate Section 2 with each combination of the support cap $m$ and the pair cap $2s+f+1$. Without the support cap allow $d-1$ and without the pair cap allow $2d$. Intersect the last column with the old $S$.

| $c$ | Neither | Support only | Pair only | Both |
|---|---|---|---|---|
| 8 | 8 | 8 | 8 | −184 |
| 9 | 63 | 63 | 63 | −54 |
| 13 | 403 | 117 | 403 | 117 |

For the stored obstruction the old first score $260$ falls to $117$, so $117+493-400-260=-50$. In all three cases the improved first score even lowers the last hole cap $\lfloor(D+S-81c)/(126-c)\rfloor$ to 16, contradicting $e=17$ directly.

**Independent terminal bound.** At all seven profiles, maximizing the original-square estimate outside $A_0=B_0=2$ gives at most 323. In that one case $t=2$ gives 493 and both caps are $G=7$. Section 3 has $\lambda=8$ and $r=3$ in both orientations. It lowers 493 to $493-2\cdot8\cdot3\cdot4=301$. Thus $E_0$ can be replaced by 323 throughout. This suffices even with the old first bound, including when $Q=3$ and there was an intermediate deletion.

Consequently $Q=1$. Complementing on side 14 now forces the stated equality case, and $T=4C_4+nd(2d-1)$ gives the count.

### A graph with the same hole counts

The [direct control](../checks/shortfall_four.cpp) gives a degree-nine graph on side 23 in `witness()`. Each integer is one row, with bit zero denoting column zero. Delete the first nine rows and columns twice. The two chosen squares have 13 and 17 holes. They are heaviest, as checked by enumerating every nine-column set at both steps and taking the nine largest row counts against each set. The final five-square has ten holes. Thus $c=13,\ e=h=17,\ f=10$ really can occur.

The actual scores are $-1491,-1483$ and the final trace loss is 530. The resulting trace is 3,764 below the target, a difference of 941 four-cycles. The original $+93$ belongs to the relaxed score calculation. This graph realizes the hole counts only.

The joint inequalities hold for variable parameters. The finite exclusion here uses $(9,4)$ specifically. Neither general shortfall four nor uniform disconnection follows. The [subsequent shortfall-four argument](shortfall-four.md) uses the support constraint even for $h<e$ and closes that family at all degrees. Propagating the full prefix constraints across multiple deletions is still open.

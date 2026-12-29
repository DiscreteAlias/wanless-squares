# A sharp bound on vertices outside complete components

[Direct enumeration](../checks/component_deficit.py) · [Two linked intervals](paired-transfer.md) · [Background](related-work.md)

This counting argument works for every remainder. It is independent of the interval comparisons. Only the last corollary also uses the [paired proof](paired-transfer.md). The results are mathematical arguments for review.

## The common-neighbor inequality

Let $A$ be the biadjacency matrix of a simple $d$-regular bipartite graph on $n$ vertices per shore, $2\le d\le n$. Put $\Phi(A)=\operatorname{tr}((AA^\top)^2)$ and let $b$ be the number of vertices **on one shore** outside components isomorphic to $K_{d,d}$. Then

$$\boxed{nd^3-\Phi(A)\ \ge\ \frac{4(d-1)^2}{d}\,b.} \tag{1}$$

For $d\ge3$ equality holds precisely for disjoint unions of complete components and components of the following form. Take $j\ge2$ copies of $K_{d,d}$ in cyclic order. Delete one edge in each. Join each deficient row to the deficient column of the next copy. For $d=2$ equality holds for every graph, including cycles on six vertices.

**Proof.** Write $t_{ij}$ for the common-neighbor count of rows $i,j$. Then $\sum_j t_{ij}=d^2$ and

$$nd^3-\Phi(A)=\sum_{i,j}t_{ij}(d-t_{ij}).$$

The sum counts ordered pairs. Discard complete components, which contribute zero. At $d=2$ every remaining component is an even cycle of length at least six. Every row has two overlaps of one and contributes two, proving the claim. Henceforth take $d\ge3$ and write $T_0=4(d-1)^2/d$.

Partition the $b$ remaining rows into classes with identical neighborhoods. A class of size $d$ would be a complete component. Call a class of size $d-1$ large, and let $h$ be their number. Distinct large classes have disjoint neighborhoods since $2(d-1)>d$.

**Pairs meeting a large class.** Each of its $d$ columns has precisely one further incident row. Any such row is alone in its own class. Let $s_i$ count how many of the $d$ columns go to each of these further rows. The positive $s_i$ sum to $d$ and are at most $d-1$. The contribution involving this class, in both orientations, is

$$2(d-1)\left(d^2-\sum_i s_i^2\right)\ge4(d-1)^2=dT_0.$$

Indeed the greatest sum of squares under these constraints comes from $d-1,1$ by moving units to the largest part until it is full. This is also the only equality partition. There is no positive contribution between distinct large classes.

**Other pairs out of the further rows.** Let $S$ be the union of all these further rows and $u_i$ the number of columns of row $i\in S$ lying in neighborhoods of large classes. Then $\sum_{i\in S}u_i=hd$. The sum of overlaps from $i$ to distinct rows outside large classes is $(d-u_i)(d-1)$. Indeed each of the $d-u_i$ columns meets $d-1$ other rows outside large classes, and each remaining column meets only large-class rows apart from $i$. All these overlaps are below $d$, so the remaining directed contribution out of $i$ is at least

$$(d-u_i)(d-1)\ge T_0(1-u_i/d),$$

strictly if $u_i<d$, since $d(d-1)>T_0$.

**Remaining rows.** Consider any other row outside large classes and $S$. Its class has size $d-r$ with $2\le r\le d-1$. It meets no large class. Its overlaps outside its own class sum to $dr$ and are at most $d-1$. Concentrating as above gives $r$ entries of size $d-1$ and one of size $r$, allowing the last also to be $d-1$. The directed contribution is therefore at least

$$r(2d-1-r)\ge4d-6>T_0.$$

Adding the three lower bounds gives $[hd+(|S|-h)+(b-h(d-1)-|S|)]T_0=bT_0$.

**Equality.** There can be no remaining rows of the last type. Every $u_i=d$, whence $|S|=h$. Each large class has two further rows sharing respectively $d-1$ columns and one column with it. No row can have two overlaps of size $d-1$, so those overlaps pair the large classes bijectively with $S$. Every paired row has one incidence left, giving a second bijection with no pair repeated. The relative permutation has cycles of length at least two. Each cycle gives precisely one component of the stated form. Conversely these components attain all the estimates. This proves (1) including equality.

## Prescribing the number of components when $d$ divides $n$

Let $n=qd$ and $1\le k<q$. Among graphs with exactly $k$ components the greatest number of four-cycles is

$$\boxed{q\binom{d}{2}^2-(q-k+1)(d-1)^2.} \tag{2}$$

Up to independent permutations of the shores, the only maximizer consists of $k-1$ complete components and the cyclic construction on $q-k+1$ blocks. For $k=q$ all components are complete.

Indeed each component needs at least $d$ vertices on each shore. For $k<q$ at most $k-1$ are complete, hence $b\ge(q-k+1)d$. The four-cycle count is $(\Phi-nd(2d-1))/4$, so (1) gives (2). Equality requires just one component outside the complete ones and equality in (1). This works also when $d=2$ since the one remaining connected cycle has prescribed length. In particular the connected loss is exactly $q(d-1)^2$. For example $d=3,n=9$ gives 27 squares unrestricted and 15 when connected.

## An explicit reduction for every remainder

For $n=qd+r$, $0\le r<d$, put $a=r/d$. Every maximizer satisfies

$$\boxed{b<B_d=\frac{9d^5}{80(d-1)^2}.} \tag{3}$$

A [later argument](uniform-components.md) gives the separate bound $b<.97d^2$. The smaller of these two estimates applies.

In particular **every** maximizer contains a complete component if $n\ge B_d$. For example $B_7<53$, so any example violating the complete-component claim for degree seven must have fewer than 53 vertices per side. This is a sufficient bound. It can greatly exceed $2d$.

To prove (3), construct a graph of trace greater than $nd^3-(9/20)d^4$. Give vertices mass $1/d$ and normalize the trace by $d^4$. For a pair of grid masses $x,y$ the largest trace at degree $x$ and side $x+y$, less $x^4$, is symmetric in the pair. Indeed bipartite complementation changes the constant singular value from $x$ to $y$ and preserves all the others. If $x\ge y$, taking a complete $y$-block in the complement gains $y^4$ in this excess before continuing with $(x-y,y)$. The remaining excess is always nonnegative.

Take $q-1$ complete unit blocks and apply this rule to $(1,a)$ on the remaining side, stopping at zero. The normalized trace is at least $q+L(a)$ where

$$
L(a)=
\begin{cases}
2a^4 & 0\le a\le1/2,\\
a^4+(1-a)^4+(2a-1)^4 & 1/2\le a\le2/3,\\
a^4+2(1-a)^4 & 2/3\le a\le1 .
\end{cases}
$$

For example the three subtractions in the middle range use $a,1-a,2a-1$. On the first range $a-L(a)\le3/8$ by monotonicity. On the other two ranges the functions $a-L(a)$ are concave. Their tangents at $.636$ and $.68$ respectively have positive slopes and their values at the corresponding right endpoints are below $.45$. Thus $nd^3-\mathcal M(n,d)<(9/20)d^4$. Combining with (1) proves (3).

For $r>0$ let $N$ be the largest integer at most $n$, congruent to $r$ modulo $d$, with $N<B_d$. The noncomplete part of any optimizer has side $b\ge d+r$ in that residue class, so $N$ exists and $b\le N$. Therefore every optimizer is the disjoint union of $(n-N)/d$ complete components and an arbitrary optimizer at side $N$ with the same degree. Removing fixed components preserves optimality by additivity, and every such choice attains the optimum. This reduces the complete-component question to finitely many orders per degree. For $r=0$ the maximum is attained only by complete components, directly from (1).

## The loss at a prescribed component count

Write $L_{n,d,k}$ for the maximum square count minus the maximum subject to exactly $k$ components. All $1\le k\le q$ occur. Start with $q-1$ complete components and any regular component of side $d+r$ (use cyclic intervals of length $d$). When $k<q$ join $q-k+1$ components by the cyclic construction, removing one chosen edge in each. No edge in a regular bipartite graph of degree $d\ge2$ is a bridge. Otherwise the two shore counts on one side of the bridge would differ by $1/d$, by counting internal edges. Thus the chosen components merge into one, with each removed edge destroying at most $(d-1)^2$ squares.

For $k<q$ the number of vertices outside complete components on either shore is at least $(q-k+1+a)d$. By (1) and the construction for (3),

$$L_{n,d,k}>(q-k+1+a)(d-1)^2-\frac9{80}d^4.$$

For $k=1$ there is also the universal upper bound $L_{n,d,1}\le q(d-1)^2$ by joining all the components of an actual optimizer if necessary. Hence for every sequence with $q/d^2\to\infty$ the connected loss divided by $q(d-1)^2$ tends to one, uniformly in the remainder.

**Corollary for the paired intervals.** If $a\in[3/8,2/5]\cup[5/7,8/11]$ and $1\le k<q$, then

$$10^{-9}(q-k)d^2\ \le\ L_{n,d,k}\ \le\ (q-k+1)(d-1)^2.$$

Indeed, if $q-k\le d^2/5$, use the last bound in the [paired proof](paired-transfer.md#6-the-outer-blocks-and-equality), which already gives the claimed lower bound in this range. Otherwise use the preceding universal estimate and $(1-1/d)^2\ge16/25$ since $d\ge5$. For the upper bound, the paired theorem gives a maximizer with $q$ components, so join exactly $q-k+1$ as above. The small absolute constant is sufficient for a uniform order bound. A [further argument](connected-period.md) gives the eventual exact increment of the cost at every remainder. An exact cost for general nonzero remainders remains open.

## Verification

Run `make component-deficit` for the [direct check](../checks/component_deficit.py). It verifies the tangents and constants using rational arithmetic, then counts four-cycles by row pairs. It finds connected components independently and tests the equality construction by recovering the missing positions and the permutation.

The enumeration covers $2\le d\le n\le9$ up to permutations, with possible repetitions of a class. Choose the lexicographically least tuple of binary row masks under both shore permutations, placing column zero in the least significant bit. The rows must be nondecreasing. If two adjacent columns agree on the prefix already chosen, the next row cannot contain a one in the higher bit and a zero in the lower bit. Swapping those columns would decrease the tuple. These are exactly the ordering restrictions in the search. Each size and prescribed component count in (2) is checked against the observed maximum.

The expected totals are 36 size pairs, 1,016,302 tested matrices and 909 equality cases for (1), counting repetitions. The program also checks 396 direct constructions with $2\le d\le12$, $2\le q\le9$, $1\le k<q$. These finite checks support the interpretation. The proofs above establish the all-size claims.

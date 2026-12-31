# Growth at smaller degree when the quotient is two

[Exact comparisons](../intervals/quotient-two/) · [Deletion price](hole-slope.md#extension-through-one-eighth) · [Fixed side comparison](cut-descent.md#3-a-fixed-side-comparison)

**Growth theorem for review.** Let $\mathcal M(n,j)$ be the maximum ordinary fourth trace of a binary $j$-regular matrix of side $n$. Fix a positive integer $d$. For $v$ on the grid of step $1/d$ write
$$
 G(v)=\mathcal M(d+vd,vd)/d^4-v^4 .
$$
By bipartite complementation, $1+G(v)$ is the best trace in units of $d^4$ for degree $d$ on side $d+vd$. If $1/2\le v\le3/5$ and $p$ is a grid increment with $0<p\le v/25$, then
$$
 \boxed{G(v+p)-G(v)>p^3.} \tag{1}
$$
In fact, when $22/43\le v\le3/5$ the gain exceeds $p/750$. We do not assume that a maximizer at the smaller degree splits.

**Range needed for changing the cut.** In particular if $.51\le x\le.60$ and $0<p\le.016$, both on the original grid, then $G(x)-G(x-p)>p^3$. For $v=x-p\ge.5$ apply (1). If $v<.5$, the squared nonconstant singular values at degree $v$ in the original units sum to $v$ and are at most $v^2$. Thus $G(v)\le v^3$. The [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) gives $G(x)\ge x^4+(1-x)^4$. For $h=.5-v,\ k=x-.5$ this yields gain at least $h/4+3k^2>4(h^3+k^3)\ge p^3$.

## 1. A dense square without assuming a complete component

If $v=.5$ there is an optimum consisting of three complete blocks at degree $vd$. For $.5<v<22/43$ the smaller problem has quotient two and remainder ratio $1/v-1>21/22$, so the [near-one result](twenty-two.md) gives a complete block. In both cases the [fixed side comparison](cut-descent.md#3-a-fixed-side-comparison) gives a gain of at least $4v^2p^2+p^4>p^3$.

For the rest take $22/43\le v\le.60$. Give each vertex mass $1/(vd)$, and write
$$
 m=1/v,\quad w=2-m\in[1/22,1/3],\quad y=m-1=1-w,\quad
 b=p/v\le.04,\quad a=1+b.
$$
Write $T$ for fourth trace in these new units and $K_A=AA^\top A$ for the integrated three-walk kernel. Let $M$ be a smaller-degree maximizer, regular of degree one on side $1+m=3-w$. Take one complete unit and the subtraction construction on the remaining side. The latter starts at one plus the sum of fourth powers from lengths $1,y$, giving
$$
 T(M)\ge2+y^4+2w^4 .
$$
Indeed the first shorter length is $y$, then $w$ occurs at least twice since $y\ge2w$.

Let $u$ be the missing mass of a heaviest whole unit. The [two comparisons](../intervals/quotient-two/README.md#child) give
$$
 u<.14w. \tag{2}
$$
The first samples the full matrix and forces $u<H\le.119$. The second uses the square $A$ of side $m$ left after deleting that unit. Regularity makes the sum of shortages on **each** shore $u$. The same parameter bounds $K_A$ by $1-u$ and prices the lost trace beyond one at $7u^2/4$. It is essential here that the first comparison puts $u$ within the range of the signed price before we invoke it.

## 2. Trace available outside the unit

Let $f,g$ be the shortages in $A$ and put $W=\int f^2+\int g^2$. We claim
$$
 m-T(A)+W\ge y(1+y)w+(2-2y+y^2)u-2u^2. \tag{3}
$$
For $Q=J-A$ the degrees are $y+f,y+g$. Dropping the closing edge in the fourth trace gives
$$
 T(Q)\le\int_Q(y+f)(y+g)=my^3+3y^2u+yW+\int_Q fg .
$$
The [complement identity](supplier-loss.md#3-consequence-after-regularizing-the-remainder) gives
$$
\begin{aligned}
 T(A)&=1-y^4+T(Q)-4(1-y+y^2)u+2(1-y)W+2u^2-4\int_Q fg\\
 &\le1+y^3-(2-y)^2u+(2-y)W+2u^2.
\end{aligned}
$$
Use $W\le2u$ to obtain (3). We will also need
$$
 \int K_A=\int_A(1-f)(1-g)\ge m-3u+W. \tag{4}
$$
Here the left integral is over **all** pairs, while $\int_A K_A=T(A)$.

## 3. Packing and a repair with at most two deletions

Enlarge the heaviest unit by mass $b$ on both shores, filling all pairs within the enlarged unit that involve a new line. This adds exactly $pd$ lines on each shore. Call the result $U$. The new lines and old lines of the unit now have degree $a$. Each old line outside the unit still needs increment $b$. With rectangles counted as ordered walks allowing repetitions,
$$
 T(U)-T(M)\ge a^4-1-4(a^2-1)u. \tag{5}
$$
Indeed, for each of its four possible positions an old hole spoils at most $a^2-1$ of the rectangles with at least one new line. The old trace remains present.

On every zero of $A$ place fractional weight $b/y\le1$. At prices $K_A+2a^2$ this has weight
$$
 \frac b y\left[\int K_A-T(A)+2a^2(my+u)\right].
$$
Trim the rows and then columns to capacities $b$. An initial row has excess $bf_i/y$ and a column has excess $bg_j/y$, so each pass loses mass at most $bu/y$ at prices at most $1+2a^2$. The integral bipartite flow theorem gives a packing of whole edges of at least the trimmed weight. In counts, every edge has capacity one and the line capacities are $pd$. This need not saturate all lines.

**Repair.** The sufficient condition used [at larger side](coupled-cuts.md#7-enlarging-the-child-on-the-original-grid), $m-a-u>a^2$, fails here even at $u=0$. Work in the current outside square. Pick any row $i$ and column $j$ both needing more degree. Add their pair if absent. Otherwise let $R$ be the nonneighbors of $j$ and $C$ the nonneighbors of $i$ in this square. Both have mass at least $m-a\ge2/3-.04>.626$. An edge $rc$ of $R\times C$ can be deleted in exchange for $ic,rj$.

Suppose $R\times C$ is empty. Put $S=N(C)$ and $V=N(R)$. They avoid $R,C$ respectively. Since line degrees have only increased since $A$, the edges from $R$ have mass at least $|R|-u$. Thus
$$
 |V|\ge1-u/|R|>.925 .
$$
If $S\times V$ is full, $|S|\le a$ since $V$ is nonempty. But all edges incident to $C$ come from $S$, so
$$
 .626-.14/3 < |C|-u\le |S|(a-|V|)\le 1.04(1.04-.925),
$$
impossible. Choose a missing $sz$ there and edges $sc,rz$ with $c\in C,r\in R$. Delete $sc,rz$ and add $ic,sz,rj$. These are distinct legal edits since $i\notin S$, $j\notin V$, and $ij$ is present. The intermediate lines retain their degrees. Each repair fills one unit of demand on each shore, and the two total demands agree. Repeat until all demands vanish. The mass estimates apply afresh since every completed operation is nondecreasing in each line degree.

## 4. The gain

Let $\Delta$ be the signed change to $U$ in the outside square. At fixed prices $K_U$ an inserted edge earns at least $K_A$, and an edge deletion costs at most $a^2$ since all degrees of $U$ are at most $a$. If the packing mass is $l$, the repairs delete mass at most $2(bm-l)$. Thus the net tangent gain is at least the packing weight less $2a^2bm$, even if a packed edge is later deleted. Using (4) and the trimming bound,
$$
 \langle K_U,\Delta\rangle
 \ge\frac b y [m-T(A)+W-(5+2a^2)u].
$$
Expanding the squared norm of the row Gram matrix gives
$$
 T(U+\Delta)-T(U)-4\langle K_U,\Delta\rangle
 =2\|U^\top\Delta\|_F^2+
 \|U\Delta^\top+\Delta U^\top+\Delta\Delta^\top\|_F^2\ge0.
$$
Since $G(v)/v^4=T(M)-1$ and $G(v+p)/v^4\ge T(U+\Delta)-a^4$, (5) gives
$$
 \frac{G(v+p)-G(v)}{4pv^3}
 \ge \frac{m-T(A)+W-[5+2a^2+(2+b)y]u}{y}.
$$
By (2) and (3) the numerator on the right is at least
$$
 w\left[y+y^2-.14\left(3+2(1.04)^2+4.04y-y^2+.28(1-y)\right)\right].
$$
The bracket has positive derivative for $y\ge2/3$ and equals $.060352$ at $2/3$. Therefore the gain exceeds $4p(.5)^3(.059)/22>p/750>p^3$ since $p\le.024$. This proves (1).

## 5. A test in which the short switch fails

Run `make quotient-repair` for the [rational constants and local controls](../intervals/quotient-two/repair.py). The program checks the complement identity, the open-walk estimates and (3) on 115,184 choices of matrix and degree parameter through side four. A second test takes the vertex mass to be $1/25$, the outside side $42/25$, $b=1/25$ and $u=17/625<.14w$. The chosen row and column need one edge each. Their common pair is present and their opposite nonneighbor sets have no edge between them. The test finds 408 possible middle holes, carries out the five-edge edit, then completes every remaining demand. This tests a local repair state. It does not assert that such a state must arise from an optimal packing or from an extremal graph.

## 6. A heaviest square whose exterior cannot take a perfect matching

The example of Section 5 concerns a prescribed pair of demands. Here is a different obstruction. Even if the chosen square is uniquely heaviest and satisfies (2), **no packing of added edges alone** need fill the exterior.

Take $d=45$, $vd=26$ and $pd=1$, so $v=26/45$ and $v+p=3/5$. Start with a unit of 26 rows and columns. Split the 45 outside rows into $R,S$ of sizes $26,19$ and columns into $C,V$ of sizes $20,25$. Fill $R\times C$ and $S\times V$, leave $S\times C$ empty, and join row $i$ of $R$ to the six columns $i,\ldots,i+5$ modulo 25 in $V$, starting at zero. Every row of $S$ and the last 19 columns of $V$ lack one edge. Delete 19 diagonal positions in the unit. Use two matchings across the cut to fill the 19 shortages on each shore and restore all degree sums to 26.

The unit has 657 edges. For a competing square with $i$ outside rows and $j$ outside columns and $0<i+j<52$ the edge count is at most
$$
 (26-i)(26-j)+ij+\min(i,26-j)+\min(j,26-i)\le651 .
$$
For a wholly outside square let $i$ count its rows in $R$ and $j$ its columns in $C$. In $R\times V$ each column has at most seven neighbors. Thus for $7\le i\le26$, $1\le j\le20$ the edge count is at most
$$
 ij+(26-i)(26-j)+\min(6i,7(26-j))\le562 .
$$
Both small integer maxima are checked directly. Hence the chosen unit is uniquely heaviest and $u=19/26^2<.14(7/26)=.14w$. Yet all zeros incident to $R$ lie in $V$, just 25 columns for 26 rows. Hall's condition fails. In fact one can add 44 disjoint edges and complete the last pair by one deletion. This shows why an argument based only on density and maximality needs to allow more than direct additions. It asserts no counterexample among maximizers.

Run `make packing` with the replay dependencies. The [constructive checks](../checks/cut_audit/packing.py) verify this example and 2,272 synthetic enlargements with $25\le vd\le50$ and $pd=1$. The latter start with subtraction constructions or regular circulant matrices, with crossing switches to vary the holes, including 1,704 trials at positive missing mass. SciPy proposes an assignment. The program checks the packing price, final degree sums, tangent estimate and actual trace gain in integer arithmetic. It compares each enlarged matrix to its own input, without assuming optimality. These tests are supplementary to the proof.

# One below a multiple of the degree

[Exact integer checks](../checks/one_below.py) · [Analytic removal lemma](quarter-removal.md) · [Other shortfalls](near-multiples.md)

**Theorem for review.** Let $n=(q+1)d-1$ with integers $d\ge2$ and $q\ge1$. Among simple $d$-regular bipartite graphs on $n$ vertices per shore,

$$\boxed{\max C_4=\frac{qd^4+(d-1)^4+(d-1)-nd(2d-1)}{4}.}$$

Every maximizer consists of $q-1$ copies of $K_{d,d}$ and the following component on $2d-1$ vertices per shore. Split each shore into sizes $d,d-1$. Use a perfect matching in the first diagonal block, put all edges in both off-diagonal blocks, and leave the second diagonal block empty. In particular the optimizer is unique up to independent permutations of the shores and is disconnected for $q\ge2$.

The aim is to force the **first** complete component for $q\ge2$. The end of the proof classifies the remaining component by complementation. The proof, including the accompanying removal lemma and finite integer calculation, is independent of the interval certificates and earlier component theorems.

## 1. Target and normalization

Give vertices mass $\lambda=1/d$. Products and integrals use this mass at each summed index. For a binary matrix $M$ of side mass $N$ with degrees at most one, write $|M|$ for its edge mass, $T(M)$ for the normalized fourth trace, $K=MM^\top M$, and $\epsilon=N-|M|$ for its missing degree. Thus $T(M)=\int_M K$, integrating over ones. On a regular graph $d^4T=4C_4+nd(2d-1)$.

Put $v=1-\lambda$. The graph in the theorem attains normalized trace $q+v^4+(d-1)\lambda^4$. Indeed the complement of the last component is a complete $(d-1)$-block and a $d$-block missing a matching. Complementation changes only the constant singular direction in absolute value. The block missing a matching has ordinary trace $(d-1)^4+(d-1)$ by the same fact. The normalized deficit of this competitor is

$$D_*=v-v^4-(d-1)\lambda^4=3(d-1)^2/d^3.$$

Take any optimizer at $q\ge2$. Successively delete $q$ heaviest whole $d$ by $d$ blocks with their lines. For each step put the chosen block first and write

$$
M=\begin{pmatrix}B&X\\Y&A\end{pmatrix},\qquad H=J-B,\quad t=|H|,\quad
h=|X|+|Y|-t,\quad E=T(M)-T(A)-1 .
$$

Here $h$ is the signed increase in missing degree. Every entry of $K$ is at most $1-t$, by padding the two neighborhoods to $d$ vertices each. In particular for the first block, writing $e=d^2t$ for its integer hole count,

$$e\le\frac{d^2D_*}{3-\lambda}=\frac{3(d-1)^2}{3d-1}<d-1.$$

If $e=0$ we have the desired component. Suppose $1\le e\le d-2$, so $d\ge3$. We will show that the first deletion loses sufficiently less than one unit of trace to contradict optimality.

## 2. The first deletion

Write $a_i,b_j$ for the row and column degrees of $H$. Since the original matrix is regular these are exactly the row degrees of $X$ and the column degrees of $Y$. Pair the holes in each row bijectively with its edges of $X$, and those in each column with its edges of $Y$. For each hole $ij$ write $a=a_i,b=b_j$ and let $g,l$ be the exterior degrees of the paired endpoints into the block. In particular $g$ is the degree in $X$ of the column paired with this hole. Then

$$\lambda\le g\le\min(e\lambda,1-b),\qquad
\lambda\le l\le\min(e\lambda,1-a),\qquad a+b\le(e+1)\lambda.$$

The degree caps follow from counting edges and swapping a line into a heaviest block. The last inequality counts the holes in the union of a row and a column.

Use $I_a=\mathbf1_{a\le1/2}$ and $c_a=(3+I_a)/2$, and likewise for $b$. We claim

$$
\begin{aligned}
E&\le2\int_H F,\\
F&=-2+2(a+b)+(1-c_a a)g+(1-c_b b)l+3t
    -\tfrac12(7-I_a-I_b)ab .
\end{aligned} \tag{1}
$$

Here is the crossing calculation. As in [Peeling, pp. 3–4](earlier/Wanless-Peeling.pdf#page=3), expand by the number of positions in crossing blocks. With $J_X=K_X-XX^\top X/2$ and $J_Y$ defined in the same way,

$$T(M)-T(A)=T(B)+2\int_X J_X+2\int_Y J_Y.$$

Indeed a walk meeting a crossing block has two crossing positions, except for walks entirely in one crossing block, which have four. Also

$$T(B)=1-4t+2\int_H(a+b)+2t^2-4\int_H ab+T(H),\qquad T(H)\le\int_H ab.$$

At an edge of $X$ in row $i$ and column $z$ of exterior degree $g$, the four terms $BB^\top X,XA^\top A,XX^\top X/2,BY^\top A$ give the respective upper bounds

$$(1-a)g,\qquad a(1-g),\qquad ag/2,\qquad t-\int_{j\in H_i} b_j.$$

The first bound has slack $(BH^\top X)_{iz}$. Integrated over the edges in low rows $a\le1/2$, this slack is at least $\int_H I_a(ag-ab)$. Indeed expand it as

$$\int_k a_k X_{kz}-\int_{j\in H_i}\int_k H_{kj}X_{kz}.$$

At fixed $z$ the mean of $a_k$ over all neighbors is at least its mean over the low neighbors if any. In the subtracted term drop $X_{kz}$, then sum over $z$ incident to $i$. This proves the integrated slack assertion. Keep half of that saving. The final bound on $BY^\top A$ subtracts $\int_H ab$ after integration. Adding the transposed calculation gives (1). No pointwise estimate for the integrated slack is required.

## 3. A common price for the later deletions

For $d=3$, suppose there is no complete component. Equal rows then form classes of size at most two. Different pairs of equal rows have disjoint neighborhoods, so there are at most $n/3$ pairs and at least $n/3$ singleton rows. Write $t_{ij}$ for the size of the intersection of two row neighborhoods. The ordinary deficit is

$$nd^3-d^4T=\sum_{i,j}t_{ij}(3-t_{ij}).$$

For a singleton row the off-diagonal overlaps sum to six and are at most two, contributing at least six. For a paired row omit its twin as well. The residual overlaps sum to three and are at most two, contributing at least four by concentrating into $2,1$. The deficit is therefore at least $14n/3>36$ for $n\ge8$, contradicting $d^4D_*=36$.

Take $d\ge4$. Define

$$Z=\frac{D_*}{2-\lambda},\qquad m=\lfloor d^2 Z\rfloor,\qquad z=m/d^2,\qquad \gamma=(2+4z)z.$$

We have $z\le1/4,\ \gamma<v^2$ and $Z+\gamma<1$. At $d=4$ use $Z=27/112$, $z=3/16$. At $d\ge5$ use $z\le Z\le16/75$ by monotonicity of $3(d-1)^2/[d^2(2d-1)]$.

We will prove the following strict saving for the first deletion in Section 4, where $E_1$ denotes its $E$.

$$d^4 E_1 +\gamma d^2(d-1-e)<d-1. \tag{2}$$

We use the [extended removal inequality](quarter-removal.md). Whenever a heaviest block has $t\le z$, its $E$ is at most $\gamma h$. For $h\ge0$ this uses the slope $(2+4t)t\le\gamma$. For $h<0$ the slope $2(1-t)$ gives the bound.

Initially $T\ge N-D_*$. At each step the estimates

$$N-D_*-\gamma\epsilon\le T\le (1-t)(N-\epsilon)$$

imply $t\le Z$, since $N\ge2-\lambda$ and $Z+\gamma<1$. The lower bound also precludes $N=\epsilon$. By integrality $t\le z$, so subtracting at most $1+\gamma h$ propagates the lower bound. This proves that the common price works at all steps.

The first step starts at regularity, so its $h$ equals $e/d^2$. Keep $E_1$ separately when summing, and denote the final missing degree by $\epsilon_f$. The final matrix has side $v$, hence $\epsilon_f\ge v-v^2=(d-1)/d^2$ and its trace is at most $v^2(v-\epsilon_f)$. The starting trace therefore satisfies

$$T_{\rm start}\le q+E_1+\gamma(\epsilon_f-e/d^2)+v^2(v-\epsilon_f)
\le q+v^4+E_1+\gamma(d-1-e)/d^2.$$

By (2) this is strictly below the construction, a contradiction.

## 4. Checking the first saving

For $4\le d<100$ the [integer check](../checks/one_below.py) verifies (2) directly from (1). For each $1\le e\le d-2$ range over positive integers $i,j$ with $i+j\le e+1$, putting $a=i/d,b=j/d$. To maximize $F$ use the larger allowed endpoint of $g$ if $1-c_a a\ge0$, the smaller otherwise, and likewise for $l$. The quantity $2d^2F$ is integral. If its largest value is $L$, (1) gives $d^4E_1\le eL$. The check is

$$d^2(eL-d+1)+(2d^2+4m)m(d-1-e)<0.$$

This is a finite check of numerical inequalities, with no enumeration of graphs.

For $d\ge100$ we have $Z\le1.5/d$, so $\gamma\le3.09/d$. Write $s=d-e\ge2$ and $P=-2d^2 F$. We have $d^4 E_1\le-e\min_H P$.

If $e\le7$, each of $a,b,g,l$ is at most $.07$, and $t\le.0007$. Hence $F\le-2+6(.07)+.0021<-1.57$. This proves (2) since $\gamma d^2(d-1-e)\le3.09d^2$.

If $e\ge8$, we show $P\ge(s-1)d/2$. This suffices because $eP\ge4(s-1)d$ while $\gamma d^2(d-1-e)\le3.09(s-1)d$.

* If both arguments are low then
  $$F\le-2(s/d)(1-a-b)+3t-\tfrac52ab.$$
  Evaluate this separately affine bound on $[\lambda,1/2]^2$ at the corners. The corresponding lower bounds for $P$ are
  $$4s(d-2)-6e+5,\qquad 2s(d-2)-6e+5d/2,\qquad 5d^2/4-6e.$$
  Each is at least $(s-1)d/2$ for $2\le s\le d$. For the middle one the difference is $(1.5s-3)d+2s$.
* Both arguments cannot exceed $1/2$. By symmetry let $a>1/2\ge b$. Using $l\le1-a$ gives
  $$F\le-1+a-ab+(1-1.5a)g+3t.$$
  For $a\le2/3$ use $g\le1-b$, obtaining $F\le-a/2-b+ab/2+3t\le-1/4+3t$. Thus $P\ge d^2/2-6e\ge(s-1)d/2$. For $a>2/3$ use $g,b\ge1/d$, then $a\le e/d$. This gives $F\le-1+a+(1-2.5a)/d+3t\le(-s+1.5)/d$, also sufficient.

Run `make one-below` from the repository root. The integer comparison uses 4,752 hole counts and 3,921,224 ordered pairs of line degrees across those cases. The greatest left side after clearing denominators is $-108$, at $d=4,e=2$. The program separately checks the original rational expression through degree 16, samples the analytic removal inequality at 5,780 scalar inputs, and counts four-cycles in 279 direct constructions. Only the first, exhaustive comparison is a numerical premise.

## 5. Equality and the remaining connected question

Strip complete components until the remaining side is $2d-1$. At each step optimality is inherited by additivity. This also starts directly at $q=1$. Put $k=d-1$. By complementation we need to maximize the ordinary fourth trace $\Phi$ at degree $k$ on side $2k+1$. A complete $k$-block and a $(k+1)$-block missing a matching give $2k^4+k$.

Take a heaviest $k$-block in such an optimizer. If it has $e$ holes then by the same neighborhood bound

$$2k^4+k\le (2k+1)k(k^2-e),\qquad (2k+1)e\le k^2-1.$$

Hence $e\le(k-1)/2$ by integrality, forcing $e=0$ for $k\le2$. Suppose $k\ge3$ and $e>0$. The [removal lemma](quarter-removal.md) at degree $k$, with $t=h=e/k^2$, bounds the ordinary trace removed by $k^4+2e^2+4e^3/k^2$.

In the residual matrix $A$ of side $k+1$ the column degrees are $k-p_j$ with $p_j\ge0$ and $\sum p_j=e$. The row overlaps $t_{ij}$ now satisfy

$$\sum_{i,j}t_{ij}=\sum_j(k-p_j)^2\le(k+1)k^2-2ke+e^2.$$

An off-diagonal overlap of $k$ requires two degree-$k$ rows both missing the same column. Column $j$ has just $1+p_j$ zeros. Thus there are at most $k+1+\sum_j p_j(1+p_j)\le k+1+e+e^2$ ordered overlaps equal to $k$, including the diagonal. Using $t_{ij}^2\le(k-1)t_{ij}+k\mathbf1_{t_{ij}=k}$ gives

$$\Phi(A)\le k^4+k+e[(2k-1)e-2k^2+3k].$$

Adding the removal bound, the excess over $2k^4+k$ is at most

$$e[(2k+1)e+4e^2/k^2-2k^2+3k]<e(-k^2+3k)\le0,$$

since $(2k+1)e\le k^2-1$ and $2e<k$. This contradicts optimality. Therefore $e=0$, forcing a complete component and leaving a block missing exactly a matching. Complementing back gives exactly the component in the statement. It is connected because two components would require side at least $2d$.

For $q\ge2$ every connected graph therefore loses at least one square. The [cyclic joining construction](connected-period.md#4-a-sharper-question-for-small-orders) loses exactly $(q-1)(d-1)^2$ here. The stronger claim that every connected graph pays at least this much is still a separate question.

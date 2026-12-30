# What earlier deletions pay for a concentrated shortage

[Concentration theorem](concentration.md) · [Bound for every prefix](deficiency-growth.md) · [Repair](indirect-repair.md) · [Matrix tests](../checks/supplier_loss.py)

**Theorem for review.** A line that loses edges to several earlier groups pays a trace cost determined by the common neighbors of its suppliers. The bound below works at every quotient, for any matched cut and any subdivision of its first side. In particular the first side may contain the entire history before the last deletion. The calculation has no error proportional to the number of deletions.

## 1. An exact loss inside the crossing terms

Give each vertex mass $1/d$. Integrate over every summed index, so the original degrees are one and $T(A)$ is ordinary fourth trace divided by $d^4$. In a regular bipartite matrix take a matched cut
$$
 A=\begin{pmatrix}P&X\\Y&D\end{pmatrix},
 \qquad \operatorname{side}(D)=1+v,\quad v\ge0.
$$
Let $c=|X|=|Y|$ be mass in one direction. For $X$ denote the degrees at the first and second ends by $\alpha_i,g_z$. For $Y$ use the transposed convention with $\beta_j,f_w$. The shortages of $D$ are $f,g$. Write
$$
 W=\int f^2+\int g^2,\quad
 A_0(t)=[t-v(t-v)_+]/2,\quad
 R=\int_X\alpha_i g_z+\int_Y\beta_j f_w.
$$

For a column $z$ in the remainder, its suppliers are the earlier rows $i$ with $X_{iz}=1$. Let $p_{ii'}$ be their common-neighbor mass **inside $P$**. Put
$$
 \Lambda_X=\int_{z,i,i'}X_{iz}X_{i'z}(1-p_{ii'}),\qquad
 \Lambda=\Lambda_X+\Lambda_Y
$$
where $\Lambda_Y$ uses the transpose. Pairs are ordered, including equal indices. Sections 1 and 2 also apply before the last deletion when $v>1$. Then $A_0(t)=t/2$ for $0\le t\le1$. Direct expansion gives
$$
 \|P^\top X\|_F^2=\int g^2-\Lambda_X,\qquad
 \Lambda_X\ge\int_X\alpha_i g_z
$$
since $p_{ii'}\le1-\alpha_i$. Thus $\Lambda\ge R$. For the whole cut we have
$$
\boxed{\frac{T(A)-T(P)-T(D)}4
 \le c^2+\int_X A_0(\alpha_i)+\int_Y A_0(\beta_j)
 +\frac W2-\frac{\Lambda}2-\frac R4.} \tag{1}
$$
For a prefix of $k$ ordinary deletions the score $S=T(A)-T(D)-k$ therefore has the upper bound $T(P)-k$ plus four times the right hand side. The improvement over the earlier crossing estimate is $2\Lambda+R$ in normalized trace units.

**Proof.** For $u_{iw}=(XD^\top)_{iw}$ the two neighborhoods in side $1+v$ give
$$
 \alpha_i-v-f_w\le u_{iw}\le\alpha_i.
$$
Consequently
$$
 u_{iw}^2\le\alpha_i u_{iw}-(\alpha_i-v)_+(\alpha_i-u_{iw})+f_w(\alpha_i-u_{iw}).
$$
Indeed $\alpha_i-u_{iw}\ge0$ and $u_{iw}\ge(\alpha_i-v)_+-f_w$. The integral of $u_{iw}$ over $w$ is $\alpha_i-\int_z X_{iz}g_z$. Hence
$$
 \|XD^\top\|_F^2\le
 2\int_X A_0(\alpha_i)-\int_X\alpha_i g_z+c^2-\int_D f_w g_z .
$$
The pure crossing trace $T(X)$ is at most $\int_X\alpha_i g_z$, by dropping the closing edge. The transposed bounds hold at $Y$. The mixed term $\langle P^\top X,Y^\top D\rangle$ is at most $\int_D f_wg_z$ by dropping the $P$ test. In the expansion of the left side of (1) each adjacent squared norm has coefficient $1/2$, the two pure traces each have coefficient $1/4$, and the mixed term has coefficient one. Substitution cancels the two negative integrals over $D$ and proves (1).

## 2. A lower bound from the distribution among earlier blocks

Give the rows and columns of $P$ matched group labels, with arbitrary group sizes. Let $I$ be the mass of its entries equal to one between different labels. For an earlier row let $l_i$ count its mass into other labels of $P$. Write $g_{az}$ for the contribution of label $a$ to $g_z$ and define $f_{aw}$ on the other shore. Put
$$
 W_{\rm groups}=\sum_a\left(\int g_a^2+\int f_a^2\right).
$$
Then
$$
\boxed{\Lambda\ge W-W_{\rm groups}-4cI.} \tag{2}
$$
In fact, if two rows have different labels, each common neighbor in $P$ uses an edge to a different label at one of the rows. Thus $p_{ii'}\le l_i+l_{i'}$. One can charge $(1-l_i-l_{i'})_+$ to every such pair in $\Lambda_X$. The uncorrected mass of different-label pairs is $\int(g^2-\sum_a g_a^2)$. Subtracting the two corrections costs at most $2\int_X l_i g_z\le2Ic$, by extending the nonnegative product to all row-column pairs. Transpose and add.

For example, suppose at every line no group supplies more than a fraction $\theta$ of its shortage. Then $W_{\rm groups}\le\theta W$. Equations (1) and (2) reduce the earlier trace upper bound by at least $2((1-\theta)W-4cI)_++R$. When applying this result one may use the actual labels of the deletions, or regroup $P$ to reduce $I$. A bound on the total shortage alone does not distinguish suppliers with identical neighborhoods from suppliers with disjoint neighborhoods.

## 3. Consequence after regularizing the remainder

Write $1+G(v)$ for the optimal normalized trace of a regular degree-one matrix of side $1+v$ on the same grid. The complement repair on [page 9 of Five Sevenths](Wanless-Five-Sevenths.pdf#page=9) gives
$$
 [T(D)-1-G(v)]/4\le -(1-v-v^2)c+(1-v)W/2+1.5c^2.
$$
For clarity, in $Q=J-D$ delete edges between excessive endpoints first. For each remaining excessive pair choose a neighbor of the column and a neighbor of the row missed by the first neighbor. These intermediates are neutral. Delete both incident edges and insert the edge between the two intermediates. The choice exists by the degree difference. At current total excess $b$ and endpoint excesses $x,y$, the three-walk kernel is at most $v^2+b+v\min(x,y)$ by summing degrees on either neighborhood. Integrating along each edit, the loss of $T(Q)/4$ per unit of excess removed is at most $2v^2+2b$ for a switch and $2v^2+2b+xy$ for a direct deletion. In a switch the intermediates stay neutral during interpolation. The extra products on direct deletions cost at most $\int_Q f_wg_z$ on distinct original edges. Expand
$$
 T(D)=1-v^4+T(Q)-4(1-v+v^2)c+2(1-v)W+2c^2-4\int_Q f_wg_z .
$$
After repair the complement has degree $v$. The kernel integral gives the claimed inequality.

If $P$ has integer side $k$ and $A$ maximizes, comparing with $k$ complete units and an optimal remainder now forces
$$
 \frac{k-T(P)}4+(1-v-v^2)c+\frac{\Lambda}2+\frac R4
 \ \le\ \int_X A_0(\alpha_i)+\int_Y A_0(\beta_j)
        +(1-v/2)W+2.5c^2 . \tag{3}
$$
The cost of creating concentrated shortages from different groups therefore competes directly with the second moment allowed by repair. For a single supplying group the deduction from (2) may vanish. Controlling such cuts also requires information on the individual lines or a change in the cut.

## 4. Direct controls and a failed stronger bound

Run `make supplier-loss`. At degree two on side seven the [direct check](../checks/supplier_loss.py) uses every bipartite cycle decomposition and every matched cut with four earlier vertices per shore. Over 4,900 cuts, (1) has eight equalities with positive crossing mass. Of 176,400 assignments into two earlier pairs of groups, 6,840 give a positive lower bound in (2).

It is false to replace $\Lambda$ by $W-W_{\rm groups}$ in (1) without paying for internal crossings. At degree 12 take two complete blocks followed by the complement of a matching on side 13. Exchange the first column of the first block with the first column of the last block. Use the original positions as the cut. Within the first 24 positions give the first six positions of each unit label one and the others label two, on both shores. In ordinary trace units the actual crossing contribution is 6,360. The upper bound in (1) is 6,936. Charging every pair of different labels with no overlap allowance would give 5,784. This counterexample concerns the proposed stronger inequality.

# A linear bound for each fixed shortfall

[Quadratic bound](uniform-components.md) · [One below a multiple](one-below.md) · [Signed removal lemma](quarter-removal.md) · [Arithmetic controls](../checks/one_below.py)

**Theorem for review.** Let $n=qd+r$, $0<r<d$, and put $s=d-r$. In any four-cycle maximizer among simple $d$-regular bipartite graphs on $n$ vertices per shore, let $b$ count the vertices per shore outside the complete components. Then

$$\boxed{b<6sd.}$$

Thus, for each fixed integer shortfall $s$, only quotients $1,\ldots,6s-1$ can remain, independently of $d$. For $s=1$ the [exact result](one-below.md) is $b=2d-1$. For varying $s$ take the smaller of the bound here and $b<.97d^2$. Neither gives $b<3d$ uniformly.

## 1. Trace budget

We may take $s\ge2$ and $u=s/d\le1/6$, by the [quadratic bound](uniform-components.md) otherwise. Remove all complete components. Write $v=1-u$ and $b/d=Q+v$. The remaining graph is optimal at its own side by additivity and has no complete component. Suppose $Q\ge6s$.

Use the [normalization and notation for deletion](one-below.md#1-target-and-normalization). Each vertex has mass $1/d$. A binary matrix $M$ of side mass $N$ and line degrees at most one has missing degree $\epsilon=N-|M|$ and normalized fourth trace $T$. Initially

$$T\ge Q+v^4=N-D,\qquad D=v-v^4.$$

Indeed take $Q-1$ complete components. On side $1+v$ complement the union of a complete block of side $v$ and any $v$-regular matrix on side one (use $r$ cyclic diagonals). The two blocks each supply a singular value $v$. Complementation replaces the constant singular value by one and preserves the others.

Put $Z=D/(2-u)$ and $\gamma=(2+4Z)Z$. We use

$$u\le Z\le1.5u-2u^2,\qquad 2u\le\gamma\le3.5u,\qquad \gamma v<3.05u.$$

For the first pair multiply by $2-u$ and use $D/u=3-6u+4u^2-u^3$. Hence $\gamma/u\le3+5u-24u^2+16u^3\le3+5u-21u^2<3.5$. Multiplying the cubic bound by $v$ gives $\gamma v/u\le3+2u-22u^2<3.05$. In particular $Z\le1/4$, $\gamma+Z<1$, and $\gamma<v^2$.

Delete a heaviest whole $d$ by $d$ block with its lines at each of $Q$ steps. Let $t=e/d^2$ denote its missing mass, $h$ the signed change in $\epsilon$, and $E$ the trace removed minus one. At every step before deletion,

$$N-D-\gamma\epsilon\le T\le (1-t)(N-\epsilon),\qquad t\le D/N\le Z.$$

The lower bound holds initially. The upper bound follows by padding the neighborhoods at an edge to size $d$. Since $N\ge2-u$ and $1-\gamma>Z$, the two bounds force $\epsilon<N$ and $t(N-\epsilon)\le D-(1-\gamma)\epsilon\le(D/N)(N-\epsilon)$. The [removal lemma](quarter-removal.md) now gives $E\le\gamma h$, using its first slope for $h\ge0$ and its second for $h<0$. This propagates the lower bound.

The final side is $v$, so $\epsilon_f\ge vu$ and $T_f\le v^2(v-\epsilon_f)$ by bounding both neighborhoods by the whole remaining side. Since $\sum h=\epsilon_f$, comparison with the initial construction yields

$$\sum_{\rm steps}(\gamma h-E)\le\gamma\epsilon_f+T_f-v^4\le\gamma vu<3.05u^2. \tag{1}$$

## 2. Early blocks force a loss

In the first $s+1$ steps we have $N\ge5s$. Thus

$$1\le e\le d^2D/(5s)\le 0.6d-s=:A,$$

using $4u-u^2\le1$. All these blocks are disjoint, and their internal entries are unchanged from the original regular optimizer after stripping complete components. In particular, none can be complete. If one has $e\le s-1$, its hole count plus that of any of the other $s$ blocks is at most $d-1$. By the [two-block pooling lemma](uniform-components.md#1-pooling-two-blocks) there must be at least two edges between it and each other block **in the regular optimizer**. This is impossible since its total boundary there is $2e$. We have proved $s\le e\le A$ at every early step.

For an early deletion write the matrix in blocks $B,X,Y,R$ in reading order and put $H=J-B$. Use $a,b'$ for the degrees of a row and a column of $H$. At a hole the union of the two lines gives $a+b'\le(e+1)/d$. Put $x=(e+1)/d+t$. The [crossing expansion](one-below.md#2-the-first-deletion) gives

$$T(B)\le1-4t+2\int_H(a+b')+2t^2\le1+(-4+2x)t.$$

At an edge of $X$ let $\chi,g$ be the actual row and column degrees in $X$. We have $\chi\le a$ and $|X|\le t$, so the union of these two lines in $X$ gives $\chi+g\le(e+1)/d$. The four terms of $J_X=(MM^\top M)_X-XX^\top X/2$ give

$$J_X\le(1-a)g+\chi(1-g)+\chi g/2+t\le x.$$

Here the final term bounds the contribution through $Y$ by $|Y|\le t$. Transpose for $J_Y$. With $W=|X|+|Y|\in[0,2t]$, the crossing contribution is at most $2xW$ and $h=W-t$. Minimizing the resulting affine lower bound at the two endpoints gives

$$d^2(\gamma h-E)\ge P(e):=e\min(4-2x-\gamma,\ 4-6x+\gamma). \tag{2}$$

## 3. Two endpoint comparisons

The minimum of two concave quadratics is concave. It suffices to prove $(1+1/s)P(e)/s>3.05$ at $e=s,A$.

* At $s$ we have $x=u+(1+u)u/s$. Both factors in (2) are at least $4-6x+u/2$ since $x\ge u$ and $2u\le\gamma\le3.5u$. Therefore
  $$\frac{(1+1/s)P(s)}s\ge(1+1/s)\left(\frac{37}{12}-\frac7{6s}\right)\ge\frac{37}{12}.$$
* At $A$, $2x\ge2(.6-u)>\gamma$, so the second factor applies. Using $x\le.6-u+1.6u/s$ gives
  $$\frac{(1+1/s)P(A)}s\ge(1+1/s)(.6/u-1)\big[.4+(8-9.6/s)u\big].$$
  For fixed $s$ this decreases in $u$. At $u=1/6$ the expression is $2.6(1+1/s)[.4+(8-9.6/s)/6]$, concave in $1/s$ on $[0,1/2]$ with both endpoint values above $3.6$.

Thus the first $s+1$ steps alone contribute more than $3.05s^2/d^2$ to the sum in (1), a contradiction. This proves the bound. The arithmetic controls in `make one-below` test instances of the comparisons. The proof in Sections 1–3 uses the inequalities over their full real ranges.

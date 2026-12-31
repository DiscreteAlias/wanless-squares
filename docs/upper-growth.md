# A growth inequality for every increment above one half

[Earlier growth proof](quotient-growth.md) · [New child comparisons](../intervals/five-eighths/README.md#child) · [Exact checks](../intervals/five-eighths/growth.py)

**Theorem for review.** Fix a positive integer $d$. On the grid with step $1/d$ put
$$
 G(v)=\mathcal M(d+vd,vd)/d^4-v^4 ,
$$
where $\mathcal M(n,j)$ is the greatest fourth trace of a simple $j$-regular bipartite graph on $n$ vertices per shore. By complementation $1+G(v)$ is the best trace for degree $d$ on side $d+vd$, in units of $d^4$. For **every** pair of grid points $1/2\le v<v+p\le1$,
$$
 \boxed{G(v+p)-G(v)>6v^2p^2+4vp^3+p^4.} \tag{1}
$$
In particular the gain exceeds $p^2$. The proof uses the earlier theorem through $3/5$ and the new density comparisons. It has no dependence on the parent cut for $[3/5,5/8]$.

## 1. Long increments

Write $x=v+p$ and $F(t)=t^4+(1-t)^4$. The [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) gives $G(x)\ge F(x)$. At $x=1$ use two complete blocks. In the degree-$vd$ problem with vertex mass $1/d$ the squared nonconstant singular values sum to $v$ and are at most $v^2$. The maximum of their sum of squares under these constraints is attained by filling one slot with $v^2$ and putting the remaining $v-v^2\le v^2$ in another. Thus
$$
 G(v)\le v^4+v^2(1-v)^2=F(v)+(2v-1)(1-v)^2 .
$$
If $p\ge1/12$, then
$$
 4p\big(v^3-(1-v)^3\big)
 =4p(2v-1)(1-v+v^2)\ge(2v-1)(1-v)^2 .
$$
Here $1-v+v^2\ge3/4$ and $(1-v)^2\le1/4$. Strict convexity gives $(1-x)^4>(1-v)^4-4p(1-v)^3$. Subtract to get (1), since its right side equals $x^4-v^4-4v^3p$.

## 2. The two squares in the trace expansion

With integrated products and Frobenius norms, the identity
$$
 T(U+V)-T(U)-4\langle UU^\top U,V\rangle
 =2\|U^\top V\|_F^2+\|UV^\top+VU^\top+VV^\top\|_F^2 \tag{2}
$$
holds for signed changes by expanding the row Gram matrix. We keep both squares.

Whenever a degree-$vd$ optimizer at side $d+vd$ has a complete component, take the regular remaining unit $U$ in mass $1/d$, so that $T(U)=G(v)$. Add $pd$ disjoint perfect matchings in its regular complement, with union $V$. Then $G(x)\ge T(U+V)$ by adjoining a complete $x$-block at degree $x$. The tangent term is nonnegative. The integrals of the matrices in the two squares are $vp$ and $2vp+p^2$. The integral of the square is at least the square of the integral here. The first inequality is strict because $U^\top V$ has zero diagonal and positive mean. This proves (1) in this case.

The complete component exists at $v=1/2$ by divisibility. For $1/2<v<1$ the smaller quotient is two and its ratio is $1/v-1$. Apply the [near-one theorem](twenty-two.md) when $v\le22/43$ and the [proof through three fifths](three-fifths.md) when $v\ge5/8$.

## 3. Short increments in the remaining range

Assume $22/43\le v\le5/8$, $0<p<1/12$. Now use vertex mass $1/(vd)$, so that the smaller optimizer $M$ has degree one on side $1+m$, where
$$
 m=1/v,\quad y=m-1,\quad w=1-y,\quad b=p/v<1/6,\quad a=1+b.
$$
Write $u$ for the holes in a heaviest whole unit, $A$ for the outside square of side $m$, and $W$ for the integral of its squared line shortages over both shores. The two independent ranges of the density estimate give
$$
\begin{array}{lll}
 1/22\le w\le1/3 &\Rightarrow& u<.14w,\\
 1/3\le w\le2/5 &\Rightarrow& u<.10w.
\end{array}
$$
Use the [earlier child comparison](../intervals/quotient-two/README.md#child) in the first range and the [new comparison](../intervals/five-eighths/README.md#child) in the second. In particular $u<.05$.

Enlarge the unit on both shores by $b$, filling every pair within it involving a new line, to form $U$. Every old exterior line needs increment $b$. As in [the packing proof](quotient-growth.md#3-packing-and-a-repair-with-at-most-two-deletions),
$$
 T(U)-T(M)\ge a^4-1-4(a^2-1)u .
$$
For two outside endpoints the kernel $K_U=UU^\top U$ equals $K_M$ since neither endpoint is adjacent to a new line. Thus $K_A\le K_U\le1$ there.

Use prices $K_A+2$ on zeros of $A$. Place fractional mass $b/y$ at each such position and trim rows then columns to increment $b$. Each initial row excess is $b/y$ times its shortage, likewise on columns. The mass lost in each pass is at most $bu/y$ at prices at most three. Integral bipartite flow at these prices gives a packing with at least the trimmed value. Edge capacities are one and line capacities are $pd$ in counts.

The [two-deletion repair](quotient-growth.md#3-packing-and-a-repair-with-at-most-two-deletions) remains valid. For clarity, if the chosen pair is occupied, let $R,C$ be the nonneighbors of the column and row. Each set has mass at least $m-a>13/30$. An edge across $R,C$ gives a one-deletion switch. Otherwise write $S=N(C),Z=N(R)$. Line degrees have only increased since $A$, so $|Z|\ge1-u/|R|>.88$. If $S\times Z$ were full, then $|S|\le a$ and
$$
 13/30-.05<|C|-u\le |S|(a-|Z|)<(7/6)(7/6-.88),
$$
impossible. A missing middle pair in $S\times Z$ and the two edges witnessing its endpoint memberships give the five-edge alternating path. No assumptions on divisibility beyond the degree grid enter this step.

Let $V$ be the resulting signed change to $U$, supported on the outside square. If the packing mass was $l$, filling deletes at most $2(bm-l)$ mass at fixed kernel price at most one. Put $Q=J-A$. The packing price minus $2bm$ thus bounds the tangent from below. Using $|Q|=my+u$ and [the open-walk bound](quotient-growth.md#2-trace-available-outside-the-unit),
$$
\begin{aligned}
 \langle K_U,V\rangle
 &\ge (b/y)\,[\int_Q K_A+2(my+u)-6u]-2bm\\
 &\ge (b/y)\,[m-T(A)+W-7u].
\end{aligned}
$$

On the outside columns the first matrix in (2) has integral $b(m-u)$, since $|A|=m-u$ and every outside row of $V$ has sum $b$. On the outside rows the second matrix has integral $2b(m-u)+mb^2$ by the column increments. Each of these two squares has area $m^2$. Cauchy–Schwarz bounds the right side of (2) below by
$$
 6b^2(1-u/m)^2+4b^3(1-u/m)+b^4
 \ \ge\ 6b^2+4b^3+b^4-(12b^2+4b^3)u/m.
$$

Finally $G(v)/v^4=T(M)-1$ and $G(x)/v^4\ge T(U+V)-a^4$. After retaining $6b^2+4b^3+b^4$ in these units, the surplus is at least $4b/y$ times
$$
 m-T(A)+W-\left[7+(2+b)y+(3b+b^2)y/m\right]u.
$$
The [complement estimate (3)](quotient-growth.md#2-trace-available-outside-the-unit) gives $m-T(A)+W\ge y(1+y)w+(2-2y+y^2)u-2u^2$. Since $2u<.10$ and $(3b+b^2)y/m<19/72<.27$, it suffices that
$$
 y+y^2-c\left(5.37+\tfrac{25}6y-y^2\right)>0,
$$
where $c=.14$ on $[2/3,21/22]$ and $.10$ on $[3/5,2/3]$, respectively. These quadratics are increasing, and their left endpoint values are $1469/45000$ and $209/1000$. This proves (1).

Run `make upper-growth coupled-controls` for the rational bounds, 98,732 strict disjoint-pair inequalities through side five and the [signed Gram expansion controls](../checks/cut_audit/changes.cpp). The latter cover 262,144 ordered pairs on side three and check both restricted integrals on 1,127 outside extensions. The proof of the theorem uses the cited density certificates and the existing interval theorems. It makes no claim about the value of $G$ at smaller arguments below one half.

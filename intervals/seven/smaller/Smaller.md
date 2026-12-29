# The smaller problems at $(17t,7t)$ and $(10t,3t)$

Working argument for review, 28 December 2026.

**Claim.** In simple regular bipartite graphs on $n$ vertices on each shore and degree $d$, write $\Phi=\operatorname{tr}((AA^\mathsf T)^2)$ for the biadjacency matrix $A$. For every positive integer $t$ the maxima at $(17t,7t)$ and $(10t,3t)$ are respectively $4967t^4$ and $246t^4$, each attained uniquely up to independent row and column permutations by the Euclidean construction. The associated maximum number of unoriented squares is $(\Phi_{\max}-nd(2d-1))/4$.

The one-third manuscript [Theorem, p. 1](../../../docs/Wanless-Third.pdf) proves the $(10t,3t)$ assertion. There are two complete $3t$ blocks and the complement of four complete $t$ blocks. Complementation changes only the singular value along constants, hence $\Phi=(3\cdot3^4+3)t^4$.

For the remaining case give each vertex mass $1/(7t)$. Matrix products and sums use these weights. Write $T(A)=\Phi/(7t)^4$ and $K_A=AA^\mathsf TA$. Set $x=3/7$ and $h=165/2401$. Let $G(a)$ denote the best $T$ on side $1+a$ and degree $a$, less $a^4$, on this fixed grid. By complementation the best score on the same side at degree one is $1+G(a)$. Thus $G(x)=h$, and the construction with a separate unit block achieves $2+h$. In general $G(a)\le a^3$ by the singular-value cap $a$ and squared singular-value sum $(1+a)a$.

## Four strict tests

For binary matrices with line degrees at most one, side $N$ and deficit $e=N-|A|$ in edge mass, the enclosed exact certificates give the following strict upper bounds.

| Test | $N$ | $e$ | Additional condition | Strict upper bound for $T$ |
| --- | --- | --- | --- | --- |
| Crop | $2+x$ | 0 | $K_A\le .987$ | $2+h$ |
| Coarse | $1+x$ | $[.005,.046]$ | None | $1+h-.1e$ |
| Fine | $1+x$ | $[.001,.005]$ | None | $1+h-.011e$ |
| Bridge | $2+y$, $y\in[1/3,.34]$ | $[.018,.1]$ | $K_A\le 1-e$ | $2+1/27-.22e$ |

We use the removal inequality from *Wanless-Variable* (V19), pp. 2–3. For a regular degree-one input let $u$ be the minimum hole mass in a unit square and $D$ the matrix left after deleting the corresponding rows and columns. The deficit of $D$ equals $u$. For $u\le1/8$, V19 (1) gives

$$
 T(A)-T(D)-1\le 2u^2(1+u).
$$

Take an optimizer on side $2+x$. Since every kernel entry is the edge mass between two unit neighborhoods, the crop test forces $u<.013$. The removal cost is at most $.1u$, so the coarse test on $D$ forces $u<.005$. At that size the cost is at most $.011u$, and the fine test forces $u<.001$.

## Separating two components

Choose a cut with equal masses on corresponding shores, of sizes $1+p,1+v$ where $p+v=x$ and $p,v\ge0$. Minimize $e+.25p$ where $e$ now denotes the crossing mass in either direction. The crop just obtained shows $e<.001$, $p<.004$. Write the blocks as $B,X,Y,D$ in reading order, and let $X$ have row and column degrees $\alpha,g$ and $Y$ have row and column degrees $f,\beta$. Write $a,b,F,H$ for the maxima of $\alpha,\beta,f,g$. Single-shore swaps and joint moves give

$$
 a+F\le1,\qquad b+H\le1,\qquad F+H\le1.25,\qquad
 a+b\le .75\ \ (p>0).
$$

For example, moving a row and column together into the first group increases the crossing count by at most $7t(1-f_i-g_j)$ before the size penalty. The edge between the moved vertices can only decrease the change. Use the reverse move when $p>0$.

The repair calculation on V19 p. 15 applies here with updated constants. More explicitly, on either diagonal of side $1+s$, $s=p,v$, let $P_s$ be the sum of the two squared external degree integrals. Use the excess reduction in the complement in *Wanless-Sharp* (S17), pp. 5–6, with zero savings. At current total excess $c$, indirect cost in quarter-trace units is at most $2s^2+2c$ by the neutral endpoints. A direct deletion at current line excesses $u_1,u_2$ costs at most $s^2+s\min(u_1,u_2)+c\le 2s^2+2c+u_1u_2/2$. This works also at $s=0$. By the exact diagonal expansion S17 (6), the gain in quarter-trace units on that diagonal is at least

$$
 (1-s-s^2)e-(1-s)P_s/2-1.5e^2.
$$

Deleting all crossings costs at most $(P_p+P_v)/2+2e^2$ by S17 p. 7, dropping favorable terms. With $W=.789>1-v/2$, the net gain divided by four is at least

$$
 (2-x-p^2-v^2)e-R-5e^2,\qquad
 R=\int_X(\alpha+Wg)+\int_Y(\beta+Wf).
$$

If $p>0$, the caps $\max(a,WH),\max(b,WF)$ sum to at most one by the four move inequalities. Raise them to sum one while keeping each at most $W$. Then each is at least $1-W$. For two charges bounded by $M$ use $z+w\le M+zw/M$. The integral of $\alpha g$ over $X$ is at most $e^2$ by extending to all pairs. Likewise for $\beta f$. Consequently $R\le e+2We^2/(1-W)< e+8e^2$ for $e>0$.

If $p=0$, set $\gamma=1.05$, $A_r=\gamma-WF$, $A_c=\gamma-WH$, $c=\gamma-W(F+H)>0$. Then $\alpha\le A_r,\beta\le A_c$. Use $s=\alpha/A_r$ and $s'=\beta/A_c$. On $X$, bound $Wg$ by $WH(1-s)+Wgs$ and write $\alpha=A_r s$. Transpose on $Y$. This gives

$$
 R\le (\gamma-c)e+c\left(\int\alpha s+\int\beta s'\right)+W(1/A_r+1/A_c)e^2.
$$

The parenthesis equals the integral of $s+s'$ over the holes of $B$, which have degrees $\alpha,\beta$. It is at most $e+e^2/(A_r A_c)$ by $s+s'\le1+ss'$. Since $c\le\min(A_r,A_c)$, $R\le\gamma e+10e^2$.

A positive $e$ thus yields a gain divided by four of at least $(2-x-x^2-1.05-.015)e>.322e$. This contradicts maximality. The two diagonals are regular and each is a connected component because its side is less than two.

## The possible split is small

Return to the unit crop with fewer than $.001$ holes. If fractions $a_0,b_0$ of its two shores belong to the same first component, then $a_0+b_0-2a_0 b_0<.001$. Minimizing over the other variable shows that both fractions lie within $.001$ of an endpoint. The endpoints must agree. Replace the minority vertices by unused vertices of the majority component. At most $.001^2$ of edges are lost, since all old edges touching a minority vertex lie in the minority corner. For a component of side $1+z$, the complement has degree $z$. A unit crop contains at least $z(1+z)-2z^2=z(1-z)$ holes. Hence the majority component has $z=p$, and $p(1-p)<.001001$ gives $p<.0011$.


## Finding a dense square in a different optimizer

Suppose $p>0$. In a degree-$v$ optimizer on side $1+v$ rescale the vertex mass so the degree is one. The new side is $3+y$ where $y=1/v-2\in[1/3,.34]$. The Euclidean construction gives normalized score at least

$$
 3+2y^4+(1-2y)^4\ge 3+1/27.
$$

Indeed, after the initial quotient three, the next quotient is two or three. If two, $y\ge1-2y$ permits at least the displayed last term. The last inequality follows by convexity or averaging $y,y,1-2y$.

Let $u$ be the missing mass of a heaviest unit square here. All kernel entries are at most $1-u$, so $3+1/27\le(1-u)(3+y)$, giving $u<.1$. Remove this unit square as before. The remaining kernel is still bounded by $1-u$, the deficit is $u$, and V19 gives score at least $2+1/27-.22u$. The bridge test forces $u<.018$. Back in the original units the degree-$v$ optimizer has a $v$-square with hole mass $E<.018v^2$.

## A weighted filling when the degree is below one half

Append mass $p$ on each shore, joining every new vertex to the opposite chosen set and filling the new corner, as on S17 p. 9. The increase in trace is at least $x^4-v^4-4(2vp+p^2)E$. Each old hole spoils at most four choices of its position times $2vp+p^2$ for the two other vertices, of which at least one is new. In the unit square $D$ left outside the chosen rows and columns each old line needs a further increment $p$. The current degrees in $D$ are $v-f_i,v-g_j$ with $\int f=\int g=E$.

The weight on the zeros of $D$ is its three-walk kernel $K_D$. We have

$$
 \int K_D=\int_D(v-f_i)(v-g_j)\ge v^3-3v^2E,\qquad
 T(D)\le2v^4+(v-2v^2)^2 .
$$

For the first inequality use $|D|=v-E$ and the two degree bounds. For the second, the squared singular values are at most $v^2$ by the row and column caps and sum to $v-E\le v$. As $2v^2\le v\le3v^2$, packing up to the cap gives the bound. Consequently

$$
 \int_{J-D}K_D\ge C(v)-3v^2E,\qquad
 C(v)=v^2(1-2v)(3v-1).
$$

Place weight $p/(1-v)$ on every zero, then trim any row exceeding $p$ and any column still exceeding $p$. Each trimming stage loses at most $pE/(1-v)$ in mass. The fractional packing retains mass at least $p-pE/(1-v)$ and total $K_D$ weight at least $p[C(v)-5v^2E]/(1-v)$ because $K_D\le v^2$. Decompose into integral packings of the same line caps by bipartite flow integrality. Here integral means binary, since the vertex capacities in counts are $7tp$. Choose one maximizing the sum of $K_D$ weight and $x^2$ times packing mass. This combined objective allows the actual packing mass to differ from the fractional mass.

Fill the selected entries. For an unmet row and column, fill their common entry if possible. Otherwise let $X,Y$ be the current nonneighbors of that column and row inside $D$. Both have mass at least $1-x$. A zero rectangle $X\times Y$ would imply that rows of $X$ send at least $v(1-x)-E$ edges into at most $x$ column mass of maximum current degree $x$. This contradicts $v(1-x)-E>x^2$ since all current degrees dominate their initial values. Thus one can delete a single edge in that rectangle and insert two edges to the unmet lines. This never decreases a degree and finishes the filling on the integer grid.

For the enlarged matrix before filling, the kernel on $D$ is at least $K_D$ and at most $x^2$. By convexity of the trace its gain divided by four under the total edit is at least the kernel paired with that edit. Equivalently use the nonnegative sum of two squared norms on S17 p. 10. Each unit of mass still needed after packing costs at most $x^2$ in this pairing, even when a packing edge itself is subsequently deleted. By the combined objective the gain divided by four is at least $p[C(v)-(5v^2+x^2)E]/(1-v)$. We conclude

$$
 \frac{G(x)-G(v)}{4p}\ge
 \frac{C(v)-(5v^2+x^2)E}{1-v}-(2v+p)E>.0034.
$$

For the numerical bound use $.427<v<x<.429$, $p<.0011$, $E<.018(.429)^2$. In particular $G(x)>G(v)+p^3\ge G(v)+G(p)$, contradicting optimality of the split. This forces $p=0$. The smaller one-third theorem determines the remaining component and all ties. Multiplying $2+h$ by $(7t)^4$ yields $4967t^4$.

## Certificate format and replay

Use Python 3.10 or later with the standard library. Run the three scripts from this directory.

```sh
python3 -B check.py
python3 -B audit.py
python3 -B arithmetic.py
```

The first two scripts use the same integer witnesses and the same test definitions. They independently enumerate the underlying orbits and use different polynomial calculations. Both check 24,219 strictly positive coefficients. The final script checks the scalar bounds. The transcripts have matching basenames. These are computer-assisted checks of the stated inequalities. The graph argument and cited earlier inputs require mathematical review.

The tests use the law on *Wanless-Path* (P23) p. 4. Sample four rows and five columns independently with replacement after a fair choice of orientation. For the sampled array $L$ put $F=N^4L_{11}L_{12}L_{21}L_{22}$, with expectation $T$. For a proposed upper bound $b$, the orbit average of $N^4(b-F-R)$ is strictly positive in every orbit. Here $R$ combines the following tests, all with nonnegative multipliers except on identities.

- There are 2,576 degree tests on old patterns, multiplied by one or two independent fresh factors $1/N-L_{ij}$. Their conditional means are nonnegative. The 125 transpose tests are identities by the orientation coin.
- There are 536 optional cap tests, each an old pattern times $k/N^2-L_{15}L_{45}L_{41}$ when $K_A\le k$. There are 88 fresh-edge identities from the mean $1/N-e/N^2$ of an independent edge, including one unconditional identity.
- The 13 rectangle tests are old patterns on two rows and three columns times $L_{34}L_{35}L_{44}L_{45}-b/N^4$. If $T\ge b$ all of these have nonnegative expectation in both orientations.

Because the sampled law is invariant under permutations of the row and column slots, each orbit of positive mass is conditionally uniform. If $T\ge b$, then $\mathbb E R\ge0$ contradicts the orbit inequalities.

Each JSON integer is divided by $10^{12}$. The first 2,701 entries are for the degree and transpose tests. When $e$ varies two such lists interpolate affinely between endpoints. The remaining entries are one shared list of cap, rectangle and edge tests, omitting caps in the coarse and fine checks. All slacks are affine in $e$ for fixed $N$. In the bridge check use the three files left, middle and right as degree-two Bernstein controls on $[1/3,.34]$ in $y$. Clearing denominators by $N^4$ gives degree at most eight. At each endpoint in $e$ the nine degree-eight Bernstein coefficients are strictly positive for each of the 1,053 orbits. No interpolation is needed for the crop. The arithmetic uses exact integers and rational numbers.

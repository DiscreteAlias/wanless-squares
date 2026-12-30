# A repair inequality using both distributions of missing degree

[Deletion history](deficiency-growth.md) · [Earlier repair](multi-deletion.md#4-the-last-two-steps-and-a-repair) · [Matrix tests](../checks/indirect_repair.cpp) · [Verification](verification.md)

**Theorem for review.** Take a binary matrix $M$ of side $d+m$, $0<m<d$, with row and column degrees at most $d$. Write $s=d-m$. Each line $i$ has shortage $\delta_i=d-\deg(i)$. Let $c$ be the sum on **one** shore and $W$ the sum of squares on **both** shores. Define
$$
\phi=\begin{cases}ds-m^2&2m\le d,\\m(2d-3m)&2m\ge d.\end{cases}
$$
There is a regular matrix $M_*$ of degree $d$ on the same side for which the ordinary fourth trace satisfies
$$
\boxed{T(M_*)-T(M)\ \ge\
 (4\phi+8m-1)c-(2d-1)W-4c^2.} \tag{1}
$$
Here $T(M)=\operatorname{tr}((MM^\top)^2)$. There is no upper restriction on $c$ beyond the degree assumptions. The term $\phi$ is positive up to $m/d=2/3$ with the endpoint excluded. The gain can still be negative if the shortages concentrate.

## 1. One repair

If a deficient row and column miss each other, add their edge. Otherwise fix any deficient row $i$ and deficient column $j$. A row $k$ missing $j$ exists and is full. It has a neighbor $l$ missed by $i$ since its degree is greater. Column $l$ is also full. Delete $kl$ and insert $il,kj$. In either operation the only degrees to increase are those of $i,j$, each by one. Let $u,v$ denote their shortages before the operation and use $c$ for the current deficiency.

We prove that each change in trace is at least
$$
4\phi+4d+8m+1-(4d-2)(u+v)-8c. \tag{2}
$$

Write $K=MM^\top M$. For row and column sets $S,T$ let $E(S,T)$ count ones between them, so $K_{ij}=E(N(j),N(i))$. If $Z$ is the edit matrix, expansion of the squared norm of the row Gram matrix gives
$$
\Delta T =4\langle K,Z\rangle+2\|M^\top Z\|_F^2+
\|(M+Z)(M+Z)^\top-MM^\top\|_F^2.
$$

**Direct insertion.** Here $\Delta T=4K_{ij}+4d-2(u+v)+1$ by this identity. Count all edges on the lines in $N(j)$ and $N(i)$ and subtract the total number of edges. The two sets of lines omit $i,j$ respectively. Hence
$$
K_{ij}\ge ds-d(u+v)-c+u+v.
$$
It suffices that $ds-\phi+c\ge2m$. In the first range $ds-\phi=m^2$. In the second it equals $(d-3m/2)^2+3m^2/4$, and $3m^2/4+1\ge2m$ for integer $m\ge2$. The case $m=1$ lies in the first range. Use $c\ge1$.

## 2. The indirect operation

Put $U=N(l)$, $V=N(k)$, $A=N(i)^c$ and $B=N(j)^c$, where complements are on the corresponding shore. Thus $U,V$ have size $d$, $A$ has size $m+u$ and $B$ size $m+v$. Let
$$
a=|V^c\setminus A|=|N(i)\setminus N(k)|,\qquad
b=|U^c\setminus B|=|N(j)\setminus N(l)|.
$$
Both lie between one and $m$ because $ij$ is present, $kj,il$ absent. With $H=K_{il}+K_{kj}-K_{kl}$, the exact trace change is
$$
\Delta T=4H+4d+4(a+b)+2(u+v)-3. \tag{3}
$$
Indeed $\|M^\top Z\|_F^2=d+2a+u$ from column $j$ of the edit and the row difference in column $l$. In the row Gram matrix entries $ii,ik,ki$ rise by one and $kk$ stays fixed. Against other rows $r$ the changes for rows $i,k$ are $M_{rl},M_{rj}-M_{rl}$. Their squared sums, counting both orientations, are $2(d-1)$ and $2(2b+v-2)$. This gives (3).

Every line in $A,B$ is full. By writing out $E(U,A^c)+E(B^c,V)-E(U,V)$ and cancelling the totals on $U,V$ we get
$$
H=ds-d(u+v)-c-D,\qquad
D=E(U^c,V^c)-E(U^c,A)-E(B,V^c).
$$
Only $(U^c\setminus B)\times(V^c\setminus A)$ has coefficient $+1$ in $D$. Thus $D\le ab$.

**A second bound from the whole rectangle.** In $(U^c\cup B)\times(V^c\cup A)$ use the following partition. The entries are coefficients in $D$.

| Row part and size | $V^c\setminus A$, $a$ | $A\setminus V^c$, $a+u$ | $V^c\cap A$, $m-a$ |
|---|---:|---:|---:|
| $U^c\setminus B$, $b$ | 1 | −1 | 0 |
| $B\setminus U^c$, $b+v$ | −1 | 0 | −1 |
| $U^c\cap B$, $m-b$ | 0 | −1 | −1 |

The nonnegative positions have capacity $m(a+b)+bu+av+uv$. There are at least $d(a+b+u+v-s)-c$ entries equal to one in the rectangle, by subtracting the capacities of the omitted lines. Every one above the nonnegative capacity costs at least one. Substituting in the identity for $H$ gives
$$
H\ge s(a+b)-ab-bu-av-uv-2c.
$$
Since $a+u,b+v\le d$, we have $bu+av+uv\le d(u+v)-uv$. Combine with the first bound and use $uv,c\ge1$. For $t=a+b$ this gives
$$
H\ge \max(ds,st)-\lfloor t^2/4\rfloor-d(u+v)-2c+1.
$$

For $2\le t\le2m$, the minimum of $\max(ds,st)+t-\lfloor t^2/4\rfloor$ equals $\phi+2m$. Up to $d$ this function is nonincreasing. From $d$ onward it is discretely concave since the increments of $\lfloor t^2/4\rfloor$ are nondecreasing. Thus if $2m\ge d$ compare $d$ and $2m$. The value at $d$ minus that at $2m$ is $3z^2-2z+d^2/4-\lfloor d^2/4\rfloor$ with $z=m-d/2$. It is nonnegative for $z=0$ and $z\ge1$, and zero at $z=1/2$ by parity. Substitution into (3) proves (2).

## 3. Summation and application to any number of deletions

Each line of original shortage $\delta$ is increased once at each remaining shortage $\delta,\ldots,1$. Thus $\sum(u+v)=(W+2c)/2$ over the history, while current deficiencies run from $c$ down to one. Summing (2) gives (1).

Now start with a regular optimizer on side $Qd+m$, $Q\ge2$, containing no complete component. Remove heaviest $d$-squares until the side is $d+m$. Use the notation of [the history bound](deficiency-growth.md#1-the-score-over-a-whole-history), with $S$ the actual trace removed beyond $(Q-1)d^4$. One has **strictly**
$$
S<2c^2+16c^3/(3d^2).
$$
At the first step the increment is $h=t>0$ since the first square is incomplete. In the potential proof $t\le2d^2/11$ and the positive $4h^3/(3d^2)$ is unused. The strict saving persists through every later step of that proof.

The repaired matrix together with $Q-1$ complete blocks cannot beat the optimizer. In particular $c=0$ is impossible. For every such history,
$$
\boxed{(2d-1)W+6c^2+\frac{16c^3}{3d^2}>(4\phi+8m-1)c.} \tag{4}
$$
This uses both shortage distributions and does not multiply the error by the number of deletions.

For example let $d/3\le m\le3d/5$. Then $\phi\ge3d^2/25$ by the two endpoint bounds on the concave second piece and monotonicity on the first. Let $G,L$ be the maximum row and column shortages. If $G+L\le d/15$, then
$$
W\le c(G+L),\qquad c\le(d+m)(G+L)/2\le4d^2/75.
$$
Dividing the left side of (4) by $cd^2$ gives at most $2/15+24/75+16(4/75)^2/3<12/25$, impossible. Also **$c>3d/25$**. Otherwise $W\le2c^2$ and the left side divided by $c$ is at most $12d^2/25+12d/25+48/625<4\phi+8m-1$. For $Q=2$, $c$ is exactly the number of holes in the first heaviest square.

These are necessary conditions. For $Q\ge3$ they restrict the shortages accumulated before the last square. They do not exclude every such history. The [supplier loss](supplier-loss.md) charges this concentration against the prior score. The [descent argument](cut-descent.md) shows when it forces a smaller counterexample.

## 4. Direct controls

Run `make indirect-repair`. The [C++ program](../checks/indirect_repair.cpp) tests the integer minimum in Section 2 for every $d\le256$. For each pair below it enumerates all matrices under the degree cap with positive deficiency. When a direct insertion exists it tests every such insertion. Otherwise it tests every permitted choice of $i,j,k,l$. It recomputes the trace from row intersections after each possible edit, checks the exact identity and both lower bounds on the indirect gradient, and counts equality in (2).

| $d$ | $m$ | Matrices | Insertions | Switches | Equality in (2) |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 259 | 936 | 36 | 36 |
| 3 | 1 | 41,479 | 295,328 | 720 | 576 |
| 3 | 2 | 6,472,686 | 63,054,375 | 90,000 | 3,600 |
| 4 | 1 | 24,997,801 | 294,615,200 | 18,400 | 7,200 |

These controls exhibit equality in the one-step inequality at small orders. They do not imply sharpness of the general disconnection or connected-loss bounds. The proof of (1) is algebraic, while (4) also uses the signed removal lemma through the history bound.

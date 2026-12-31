# Two estimates for repairing a complement

[Supplier identity](supplier-loss.md#3-consequence-after-regularizing-the-remainder) · [Gram identity](upper-growth.md) · [Finite checks](../checks/thirds_repair.cpp)

**Lemma for review.** Give each vertex mass $1/d$ and integrate over every summed index. Let $D$ be a binary square on side $m=1+v$ with degrees at most one, $3/5\le v\le2/3$. Write $f,g$ for its row and column shortages,
$c=\int f=\int g$ and $W=\int f^2+\int g^2$. Let $1+G(v)$ be the largest normalized fourth trace $T$ on the same grid at regular degree one. Then
$$
 \boxed{\frac{T(D)-1-G(v)}4\le -L(v)c+.20W+2.10c^2,\qquad
 L(v)=1-v-v^2+.45(1-v)(2v-1).} \tag{1}
$$
The linear gain pays for some of the negative value of $1-v-v^2$ above the golden ratio conjugate. The coefficient of $W$ matters when a few lines carry most of the shortage.

Put $Q=J-D$, with degrees $v+f,v+g$. The complement identity is
$$
 T(D)=1-v^4+T(Q)-4(1-v+v^2)c+2(1-v)W+2c^2-4\int_Q fg .
$$
Here $\int_Q fg=\int_{ij}Q_{ij}f_i g_j$. We repair $Q$ to a degree-$v$ square $A$, so $T(A)\le v^4+G(v)$ by the same identity.

First delete ones between excessive rows and columns until none remain. Let $U$ be the result, with excesses $F,G_c$ of integral $b$ on each shore, and let $W'=\int F^2+\int G_c^2$. For any remaining excessive row $i$ and column $j$, choose a neighbor $k$ of $j$, then a neighbor $l$ of $i$ missed by $k$. Row $k$ is neutral and has smaller degree than $i$, so this is possible. Column $l$ is also neutral. Erase $il,kj$ and insert $kl$. Repeat. Each edit reduces the total excess by one edge mass. No new edge touches a still excessive endpoint. In particular every $k,l$ used in a switch was neutral **already in $U$**, since a line excessive in $U$ missed every opposite line that remains excessive.

## 1. Recovering a quadratic term

Write $K_M=MM^\top M$. At row and column excesses $x,y$ and total excess $a$ per shore,
$$
 K_M(i,j)\le v^2+a+v\min(x,y)
$$
by summing degrees on either neighborhood. This holds also for entries in $[0,1]$. Use
$$
 T(M+V)-T(M)-4\langle K_M,V\rangle
 =2\|M^\top V\|_F^2+\|(M+V)(M+V)^\top-MM^\top\|_F^2 .
$$
Set $\delta=v^2/(2m)$. For $x,y\in[0,1]$,
$$
 v^2+xy-v\min(x,y)\ge v(x+y)/2\ge 2\delta(x+y).
$$
For $x\ge y$ check $x=y$ by a square and $x=1$ at $y=0,1$ by linearity, using $v\ge1/2$. The fall in $W$ is at most twice the integral of $f_i+g_j$ on the direct deletions. Using the tangent at $Q$ therefore gives
$$
 (T(Q)-T(U))/4\le (2v^2+c)(c-b)+\int_Q fg-\delta(W-W').
$$

For the switches use the single tangent at $U$, with $V=A-U$. Each erased edge costs at most $v^2+b$ by initial neutrality at one end. Insertions have nonnegative price. For $H=AA^\top-UU^\top$ we have $H\mathbf1=-vF-U G_c$. Completing the square against $-v(F_i+F_j)/m$ gives
$$
 \|H\|_F^2\ge (2v^2/m)\int F^2-2(v/m)^2b^2.
$$
Indeed the inner product with that comparison matrix is at least $(2v^2/m)\int F^2$. For $G_c(j)>0$ the column integral of $U^\top V$ at $j$ is $-vG_c(j)$ since its edits are deletions at initially neutral rows. Thus $\|U^\top V\|_F^2\ge(v^2/m)\int G_c^2$ by Cauchy–Schwarz. It follows that
$$
 (T(U)-T(A))/4\le2(v^2+b)b-\delta W'+(v/m)^2 b^2/2 .
$$
Add, use $c(c-b)+2b^2\le2c^2$, and substitute in the complement identity. With $L_0=1-v-v^2$ the result is
$$
 \frac{T(D)-1-G(v)}4\le -L_0c+(\omega_0-.5)W+
 [2.5+.5(v/m)^2]c^2,\qquad \omega_0=1-v/2-\delta. \tag{2}
$$

## 2. Capacity during a switch

This time integrate the tangent throughout each edit, interpolating all changed entries together. Write $M$ for the current matrix, $a$ for current total excess per shore and $x,y$ for current excesses at $i,j$. Define
$$
 D_0=(1-v)(2v-1),\qquad C_0=\frac{2v-1+\sqrt{v(2v-1)}}2 .
$$
We claim the instantaneous loss of $T/4$ per unit of excess removed in a switch satisfies
$$
 J_0=K_M(i,l)+K_M(k,j)-K_M(k,l)
 \le 2v^2+2a-D_0+C_0(x+y). \tag{3}
$$

Use row weights $R=M_{\cdot l},\,S=M_{\cdot j}$ and column weights $V=M_{k\cdot},\,B=M_{i\cdot}$.
Their masses are respectively $v,v+y,v,v+x$. For weights, use $S\setminus R=S(1-R)$ and $V\cup B=V+B(1-V)$. Put
$u=|S\setminus R|,\,t=|B\setminus V|$ and $E(R,B)=\int_{ij}R_i M_{ij}B_j$. Then
$$
 J_0=E(R,B)+E(S,V)-E(R,V)\le E(R,B\setminus V)+E(S,V).
$$
The latter is at most $vt+v^2+a$ by the column degrees. Transposing gives the bound with $u$ in place of $t$. If $\min(u,t)\le1-v$, this already saves $v(2v-1)\ge D_0$ against $2v^2+2a$.

Otherwise count all edges on $V\cup B$, at most $v(v+t)+a$. We can subtract the edges from rows of weight $(1-R)(1-S)$, of mass $1-u$, since pointwise
$$
 R B(1-V)+S V\le[1-(1-R)(1-S)][V+B(1-V)].
$$
At most $(1-u)(1-t)$ of their edge mass goes outside those columns, so
$$
 J_0\le2v^2+a-\big[(1-u)(v-1+t)-v(t-v)\big].
$$
The bracket decreases in both variables for $u,t\ge1-v$. Use $u\le v+y,t\le v+x$ to bound it below by $D_0-(2v-1)(x+y)-xy$. Independently, the two erased edges cost at most $2v^2+2a$ by neutrality. For $s=x+y$ the saving against the latter bound is at least
$$
 \max(0,D_0-(2v-1)s-s^2/4)\ge D_0-C_0s.
$$
The two pieces meet at $s=D_0/C_0$ since $4C_0(C_0-(2v-1))=D_0$. This proves (3).

On a direct deletion the loss is at most $v^2+a+v\min(x,y)\le5v^2/4+a+xy$, hence bounded by the right side of (3) plus $xy$ since $3v^2/4\ge D_0$. The extra products integrate to at most $\int_Q fg$ on distinct original entries. Integrating $2a$ gives $c^2$, and integrating $x+y$ gives $W/2$ by differentiating the two squared excess integrals. The complement identity gives
$$
 \frac{T(D)-1-G(v)}4\le -(L_0+D_0)c+(\omega_1-.5)W+1.5c^2,
 \qquad\omega_1=3/4+\sqrt{v(2v-1)}/4 . \tag{4}
$$

## 3. Combining the estimates

Take $.55$ times (2) plus $.45$ times (4). Since $v/m\le.4$, the quadratic cost is at most $.55(2.58)+.45(1.5)=2.094$. The function $.55\omega_0+.45\omega_1$ is decreasing. Indeed $\omega_0'=-1+1/(2m^2)$ and $\omega_1'=(4v-1)/(8\sqrt{v(2v-1)})$ both decrease, and the combined derivative is negative at $3/5$. Its value there is below $.70$ using $\sqrt{.12}<.347$. This proves (1).

## 4. Finite tests

Run `make thirds-repair`. For all grid parameters $1/2\le v\le1$ and side at most five vertices, the [test](../checks/thirds_repair.cpp) examines all 6,482,341 binary complements with minimum degree at least $vd$. It checks both repair losses before complementation, including the Gram remainder and the radical by integer arithmetic. A fixed order uses 2,888,672 switches across 2,797,880 matrices. The separate check below covers all choices of a switch at the upper endpoint on five vertices.

At $d=3,v=2/3$, permute the two shores separately to put $i=j=0,k=l=1$. Test every local binary state with the prescribed entries, excesses and neutral lines. Even allowing direct deletions elsewhere, all 29,439 states pass, including 225 with no direct deletion available. In ordinary counts use $6/5<(1+\sqrt 2)/2$ for the coefficient $d C_0$ in (3). Interpolate all three changed entries together. The slack is cubic, and its four Bernstein coefficients multiplied by 2430 have minima $3402,12798,12474,19440$. The program recovers them from the four samples at thirds. These tests complement the all-order argument. The lemma alone does not force a small cut.

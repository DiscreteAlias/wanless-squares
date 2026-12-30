# Three below a multiple of the degree

[Finite proof](../checks/shortfall_common.hpp) · [Second implementation](../checks/shortfall_replay_common.hpp) · [Verification](verification.md) · [Uniform range](twenty-two.md)

**Computer-assisted theorem for review.** Let $d\ge4$, $q\ge1$, $m=d-3$ and $n=qd+m$, all integers. In a simple $d$-regular bipartite graph on $n$ vertices per shore the largest possible number of four-cycles is

$$
\boxed{\frac{qd^4+m^4+27m-\delta-nd(2d-1)}4},\qquad
\delta=\begin{cases}
0&d\equiv0\pmod 3,\\
24&d\equiv1\pmod 3,\\
36&d\equiv2\pmod 3.
\end{cases}
$$

The maximizer is unique up to independent relabeling of the shores. Write $J_k$ for a complete square of side $k$, use $\oplus$ for disjoint union, and take complements inside the displayed bipartite square. With $P$ the degree-three optimum on side $d$, the answer is

$$
(q-1)J_d\ \oplus\ \overline{J_m\oplus\overline P}.
$$

To build $P$, take complete degree-three blocks, leaving zero, four or five vertices per shore according as $d$ has residue zero, one or two modulo three. On four use a complete square minus a matching. On five use the complement of a four-cycle and a six-cycle in disjoint union. Thus the side outside the complete degree-$d$ components is exactly $2d-3$. In particular every maximizer is disconnected when $q\ge2$.

## 1. Target and dependencies

Use the ordinary fourth trace $T(M)=\operatorname{tr}((MM^\top)^2)$. At degree $d$ and side $n$, $T=4C_4+nd(2d-1)$. It adds over components. Complementation changes $T$ by $(n-d)^4-d^4$ because only the constant singular direction changes in absolute value.

For integers $N\ge k>0$ put $F(N,k)=\lfloor N/k\rfloor k^4+F(k,N\bmod k)$, with $F(N,0)=0$. This is an attainable trace. For $N=jk+a$ with $0<a<k$, use $j-1$ copies of $J_k$. On the remaining side $k+a$ take $\overline{J_a\oplus A}$, where $A$ is a degree-$a$ construction on side $k$ of trace $F(k,a)$. The union inside the bar is regular of degree $a$. Complementing it adds $k^4-a^4$ to its trace $a^4+F(k,a)$, proving the recurrence by induction. At zero remainder use $j$ complete blocks. No upper bound is assumed in this construction.

The displayed $P$ has trace $F(d,3)=27d-\delta$, and our candidate has trace $qd^4+m^4+R$ with $R=F(d,3)-3^4=27m-\delta$.

Strip all complete components from a maximizer. The remaining graph is optimal by additivity and has side $Qd+m$ with $Q\ge1$. We claim $Q=1$.

* At $d=4$ apply the [one-third theorem](Wanless-Third.pdf#page=1). At $d\ge66$ apply the [variable-shortfall theorem](twenty-two.md).
* Otherwise the [fixed-shortfall bound](near-multiples.md) gives $Q\le10$. Assume $2\le Q\le10$. The [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur) applies at this side. All $d$ by $d$ blocks have at least two holes, a property preserved on deleting lines.

We now give the finite contradiction. The argument also applies to two smaller complementary problems in Section 6. To make these substitutions explicit use $m=d-s>0$, $H=sm$ and $R=F(d,s)-s^4$. To attain $Qd^4+m^4+R$, take a degree-$s$ construction of trace $F(d,s)$ on side $d$. Its complement is regular of degree $m$ and has trace $m^4+R$. Use this complement as $A$ in the displayed construction with $k=d$, $a=m$ and $j=Q$. In the main calculation $s=3$.

## 2. Deletion states

Use [Sections 2–3 of the two-below proof](shortfall-two.md#2-the-deletion-calculation). Delete a heaviest $d$ by $d$ block with its rows and columns, writing the current matrix in blocks $B,X,Y,C$ in reading order. Let $e$ be the number of holes in $B$, $x=|X|$, $y=|Y|$, $h=x+y-e$ and $E=T(M)-T(C)-d^4$. Vertical bars count ones. A state with $k$ deletions left has side $N=kd+m$, deficiency $c=Nd-|M|$, and an upper bound $S$ on the sum of earlier $E$ values. Start at $k=Q$, $c=S=0$. Put $D=md^3-m^4-R$.

At every step $T(M)\ge Nd^3-D-S$. Each entry of $MM^\top M$ counts edges in a rectangle extendible to a $d$ by $d$ block, so $T(M)\le(d^2-e)(Nd-c)$. Hence
$$
2\le e\le U=\left\lfloor\frac{D+S-d^2c}{Nd-c}\right\rfloor .
$$
The replay checks $Nd>c$, discards $U<2$, and then checks $4U\le d^2$. The [quarter-removal lemma](quarter-removal.md) gives $E\le L(e,h)$ where
$$
L(e,h)=\begin{cases}
\lfloor (2d^2+4e)eh/d^2\rfloor&h\ge0,\\
2(d^2-e)h&h<0.
\end{cases}
$$
Both branches increase weakly with $e$. The crossing counts lie in $[\max(0,e-c),e]$, and the new deficiency is $c+h$.

* At the first deletion $h=e$. Use the lesser of $L(e,e)$ and the [first-deletion bound](shortfall-two.md#the-first-deletion) for each $2\le e\le U$. Evaluate that bound twice, replacing a whole line when $t=0$, $e\ge d$ and its hole count is at least $d-2$ or at least $d-1$, respectively. Both are valid because the kernel bound applies to each entire line. Take the smaller complete evaluation.
* At intermediate steps use all $\max(-U,2-2c,-c)\le h\le U$ and update to $(c+h,S+L(U,h))$. Keep the largest score at each new deficiency. This can only enlarge the feasible upper bounds.

At the last step let $f=c+h-H$ count holes in the final $m$ by $m$ square. Require $0\le f\le m^2$. Its trace loss from $m^4$ is at least
$$
P(f)=\max\{(2m^2-f)f,\ 4m^2f-(2m-3)(f^2+f)-2f^2-3f\}.
$$
The first term uses $T(C)\le |C|^2$. For the second expand in holes as in the first deletion. The two incident hole degrees $i,j$ at each hole satisfy $ij\ge i+j-1$ and $i+j\le f+1$. Here $m\ge2$.

Enumerate $\max(-U,H-c,2-2c)\le h\le U$. A survivor needs $S+L(U,h)-P(f)\ge R$. Also
$$
l=\max(2,|h|,\lceil c/(Q-1)\rceil)\le e\le u=\min(U,h+2c).
$$
Indeed deletion cannot decrease the minimum number of holes, and the previous $Q-1$ signed increments sum to $c$, each at most $e$.

## 3. Keeping the original squares

We need two different upper bounds for the same terminal trace. The first retains the exact row and column constraints. It is most useful in small degrees. Transpose if necessary to have $x\ge y$. Enumerate $x+y=e+h$ with $\max(0,e-c)\le y\le x\le\min(e,H+f)$. The last cap counts available degrees on the exterior lines.

Let $A,B'$ be the maximum row and column hole counts of $B$. They satisfy
$$
\min(A,B')\ge\lceil e/d\rceil,\quad A+B'\le e+1,\quad
A\le\min(d-\lceil y/m\rceil,m+e-x),\quad
B'\le\min(d-\lceil x/m\rceil,m+e-y).
$$
The union of the two lines accounts for the sum bound. The first upper bound for $A$ follows by swapping a row. The second uses the fact that the maximum row supplies at most $m$ of the $x$ edges and all other rows supply at most $e-A$. Transpose for $B'$.

At a hole write $a,b$ for its two line counts, $p,q'$ for the crossing degrees on those lines and $\alpha=p/a,\ \beta=q'/b$. For a crossing edge of the row, the degree $g$ of its column in $X$ is at most
$$G=\min(d-B',x,e+1-a,s+f).$$
Indeed swap a column, count the available edges, use $g-1\le x-p\le e-a$, and observe that the exterior column has at least $m-f$ internal ones.

Apply [the crossing expansion](shortfall-two.md#3-counting-the-crossing-walks) with $t=0,2$. Put $p_*=\min(a,m,x)$ and
$$
U_X=tab+\max_{1\le g\le G}\left[2(d-a)g+2p_*\min(m,d-g)+p_*g-tag\right].
$$
For $x=0$ take $U_X=0$. The edge expression before the $tab$ correction is increasing in $p$ at fixed $g$, and piecewise affine in $g$ with break at $s$. Test $1,\min(G,s),G$. Use the transposed $U_Y$ for the column. As in that expansion the $tab$ correction is justified after summing along lines. It restores the slack subtracted as $tag$.

Then $E$ is at most $-4d^2 e+2e^2+4xy$ plus the sum over holes of
$$
2d(a+b)-4ab+\min(e,ab)+\alpha U_X+\beta U_Y-4\alpha\beta ab.
$$
For each corner $(i,j)$ of the unit square, maximize the expression at $(\alpha,\beta)=(i,j)$ over $1\le a\le A,\ 1\le b\le B'$ to obtain $V_{ij}$. By bilinear interpolation, the four weights sum over the holes to $z-h,x-z,y-z,z$ in order $00,10,01,11$, since $\sum\alpha=x,\sum\beta=y$. The weighted upper bound is affine in $z$. Use the larger endpoint value on $[\max(0,h),y]$. Minimize the resulting bound over $t$ **before** maximizing over $x,A,B'$. Call the result $E_0$.


## 4. Letting the final two groups move

The second bound acts on $M$ before its last deletion. Suppose $l\le e\le u$. The original crossing count $e+h$ is at most
$$B_*=\min(2(H+f),H+f+u-c).$$
Write $j_0=\lfloor d/2\rfloor$. Use this bound only if $m>j_0$ and $2j_0(d-j_0)>B_*+2c$. Otherwise skip the moving-group test and retain the original-square test.

Move a line to the other group whenever it has more crossing than internal edges. Each move reduces the crossing count by at least one. If a group side first reaches $j_0$, its opposite side has size $b\ge j_0$. The crossing count is then at least
$$j_0(d-b)+b(d-j_0)-2c\ge2j_0(d-j_0)-2c,$$
a contradiction. At termination every line has at least as many internal edges as crossing edges.

After transposition write the two diagonal rectangle sizes as
$$
A=d-r,\quad B=d-t,\quad P=m+r,\quad Q'=m+t,\qquad
j_0+1-m\le r\le t\le d-j_0-1 .
$$
These are local offsets, unrelated to the remainder. To bound departures from either original square of side $n_0$, put $a=n_0-\lfloor(d-1)/2\rfloor$. A line at its first departure has at most $\lfloor(d-1)/2\rfloor$ internal ones. If $j$ opposite lines have already left at least once, this exposes at least $a-j$ original holes among lines yet to leave. No such hole is counted twice. The first $k$ distinct departing lines therefore require at least $ak-\lfloor k^2/4\rfloor$ holes, since the sum of the $j$ counts is at most the product of the two departure counts. Use
$$
k=\min(2a,r_++t_+)\quad(n_0=d),\qquad
k=\min(2a,(-r)_++(-t)_+)\quad(n_0=m).
$$
The initial hole budgets are $u,f$, respectively. Here $z_+=\max(0,z)$.

Let $U,V$ count holes in the new rectangles, $x,y$ the new crossing counts from the first and second row groups. Put $Z=U+V$, $W=U-V$, and $K=(d+m)d-c-AB-PQ'$. Counting entries gives
$$
x+y=K+Z,\qquad Z\le Z_{\max}=B_*-|r|-|t|-K.
$$
At least $|r|+|t|$ moves were needed. Summing row and column degrees separately also gives
$$
\max\{A t_++P(s-t)_+,B r_++Q'(s-r)_+\}\le B_*+c.
$$
Indeed rows in the first rectangle have room for at most $B$ internal entries, and similarly on the other three sides. Furthermore
$$
|W-m(s-r-t)|\le c.
$$
To see this, $x=At+U-\epsilon_1$ and $x=Q'(s-r)+V-\epsilon_2$ where $\epsilon_1,\epsilon_2$ are the deficiencies on the first row group and the second column group, respectively. Both lie in $[0,c]$.

Finally $U\ge U_0$ where
$$
U_0=\max\{A(-t)_+,B(-r)_+,l-d^2+\min(A,d)\min(B,d)\}.
$$
Use the degree caps and restrict the rectangle to at most $d$ lines in each direction, then pad up to a $d$ by $d$ square. It has at least $l$ holes. Define $V_0$ by substituting $(s-r,s-t)$ for $(r,t)$.

## 5. Trace after moving lines

Put
$$
a=2B(s-r)+2Pt+t_+(s-r)_+,\qquad
b=2A(s-t)+2Q'r+r_+(s-t)_+.
$$
At a hole of the first rectangle let $i,j$ be its row and column hole counts, and
$$
p_*=\min(t+i,B-i),\qquad q_*=\min(r+j,A-j).
$$
These are upper bounds for the crossing degrees $p,q'$ on those lines by the degree caps and the stopping rule. Define
$$
X_*=(2P-\max(1,s-r))p_*,\qquad
Y_*=(2Q'-\max(1,s-t))q_* .
$$
For $\lambda=0,4d$, let $F_\lambda$ be the maximum of
$$
\begin{aligned}
&-4AB+2Ai+2Bj-4ij+\max\{X_*,Y_*,X_*+Y_*-2p_*q_*\}\\
&\hspace{40pt}-\lambda(t+i-p_*)/i-\lambda(r+j-q_*)/j
\end{aligned}
$$
over $\max(1,-t)\le i\le B,\ \max(1,-r)\le j\le A$. Use $G_\lambda$ for the analogous second rectangle, replacing $(r,t)$ by $(s-r,s-t)$. We claim
$$
T(M)\le (AB)^2+(PQ')^2+F_\lambda U+G_\lambda V+
3(U^2+V^2)+ax+by+4xy+2\lambda c. \tag{1}
$$

**Internal walks.** Expand about the full rectangle. For the first rectangle the contribution is at most $(AB)^2+3U^2$ plus $\sum_{\rm holes}(-4AB+2Ai+2Bj-4ij)$. The quadratic term contributes $2U^2$ in addition to the line squares, and the trace of the hole matrix is at most $U^2$. The other rectangle is identical with exchanged sizes.

**Opposite crossings.** Each of $xy$ pairs contributes at most four. A hole in either rectangle spoils any pair using the two lines at that hole. Summing the products $pq'$ over holes in both rectangles counts a spoiled pair at most twice, so subtract twice this sum from $4xy$.

**Adjacent crossings and four crossings.** Consider a crossing edge from the first row group to the second column group. Denote the crossing degrees at its ends by $p,g$ and the corresponding internal hole degrees by $i,j'$. As in [the crossing count](shortfall-two.md#3-counting-the-crossing-walks), the edge contributes at most
$$2(B-i)g+2(P-j')p+pg$$
to these terms. This follows by bounding common internal neighbors by the internal degree at the edge, and dropping the closing test for four crossings.

Let $\Delta_p=t+i-p,\ \Delta_g=s-r+j'-g$ be the actual degree deficiencies. On summing over the $x$ crossing edges,
$$
\sum p=tx+\sum_{\text{first holes}}p-\sum\Delta_p,\qquad
\sum g=(s-r)x+\sum_{\text{second holes}}g-\sum\Delta_g.
$$
Here the unqualified sums are over edges in this orientation. Use these identities for the $2Pp,2Bg$ terms. The remaining contributions satisfy
$$
pg-2ig-2j'p-2P\Delta_p-2B\Delta_g
\le t_+(s-r)_+-i\max(1,s-r)-j'\max(1,t).
$$
Indeed $pg-ig-j'p=(p-i)(g-j')-ij'\le t_+(s-r)_+$. If both factors are negative their product is at most $ij'$. Next $g+\Delta_g\ge\max(1,s-r)$ and $p+\Delta_p\ge\max(1,t)$ at the edge, with $i\le B,\ j'\le P$. This proves the inequality. Sum it and use the transposed count for the other orientation.

These counts give $ax+by$, and at each first-rectangle hole the remaining crossing contribution is at most
$$
(2P-\max(1,s-r))p+(2Q'-\max(1,s-t))q'-2pq'.
$$
It is bilinear. Maximize over the four corners of $[0,p_*]\times[0,q_*]$ to obtain the maximum in $F_\lambda$ (the two linear coefficients are positive).

**Charging deficiencies.** For each line with holes divide its deficiency equally among them. The sum assigned over both rectangles is at most $2c$. Subtract $\lambda$ times the assigned amount and add $2\lambda c$ globally. Replacing $p,q'$ in the subtracted amounts by their caps only raises the upper bound. This proves (1).

**Exact maximization.** The line expression before rounding is separately convex on the pieces cut at $i=B-d/2$ and $j=A-d/2$. For example, the price term in $i$ is zero on the lower piece and $-2\lambda+\lambda(2B-d)/i$ on the upper one. Here $2B>d$, and all other terms are affine or maxima of affine terms in $i$ on the piece. Test the endpoints and the floor and ceiling of each break within range. Round each subtracted nonnegative fraction down at these candidates.

For $w=K+Z$, relaxing $x-y$ to an arbitrary real gives
$$
ax+by+4xy\le (a+b)w/2+w^2+(a-b)^2/16.
$$
Substitute $2U=Z+W,\ 2V=Z-W$. The right side of (1) is now convex in $(Z,W)$ for fixed $\lambda$. Use
$$
\begin{aligned}
\max(2U_0-Z_{\max},m(s-r-t)-c)&\le W\le\min(Z_{\max}-2V_0,m(s-r-t)+c),\\
\max(2U_0-W,2V_0+W)&\le Z\le Z_{\max}.
\end{aligned}
$$
At each endpoint of the $W$ interval and at $W=U_0-V_0$ if feasible, use both endpoints in $Z$. This includes every vertex. Compute on scale 16, then round down. Take the better upper bound over the two prices for each pair of sizes. Maximize over the sizes and subtract $d^4+m^4$ to get an upper bound $E_1$ on $T(M)-d^4-m^4$.

## 6. Finite conclusion

If $S+E_1<R$, discard the whole interval $[l,u]$. Otherwise try each integer $e$ in it. Require $S+L(e,h)-P(f)\ge R$ and repeat Section 4 with $l=u=e$. For each case still possible the fixed squares of Section 3 require $S+E_0-P(f)-R\ge0$.

| Main comparison | Result |
|---|---:|
| $5\le d\le65$, $2\le Q\le10$ | 549 pairs |
| Calls to the moving-group test including singletons | 261,719 |
| Of these, repeated tests at a specified $e$ | 22,840 |
| Calls to the original-square bound | 14,695 |
| Pairs reaching that last bound | 80 |
| Largest retained excess | $-50$ at $(d,Q)=(8,2)$ |

Run `make shortfall-three`. The [primary code](../checks/shortfall_three.cpp) uses the endpoints just proved. The [second code](../checks/three_replay.cpp) enumerates integer hole differences, all incident hole degrees, the exterior degrees and the possible integral weights at the double corner. The last enumeration suffices because that objective is affine with integral endpoints. The two programs use the same mathematical conditions. They agree on the counts and results for every pair. This rules out $Q\ge2$. The margin is a bound on the final tests only. It does not measure the optimal connected loss.

Both programs also apply the comparison to degree seven on side 17 and degree eight on side 19 with $m=3$, $Q=2$, and $s=d-3$. The respective final excesses are $-26,-66$. These are cross-checks for the smaller table below.

## 7. The last component

Put $m=d-3$. Construct the cubic graph $P$ on side $d$ from copies of $K_{3,3}$, leaving side $0,4,5$ according as $d$ has residue $0,1,2$ modulo three. On side four use the complement of a matching. On side five use the complement of $K_{2,2}\sqcup C_6$. The trace is
$$T(P)=27d-\delta,\qquad \delta=(0,24,36)_{d\bmod 3}.$$
Indeed the two tails have traces $84,99$. This is the unique cubic optimum up to permutations within each shore. The [common-neighbor inequality](component-deficit.md#the-common-neighbor-inequality) bounds the side outside complete cubic components of any winner by $3\delta/16<7$, so the specified tail size is forced. Complementation reduces the two tails to a matching and to a degree-two optimum, respectively. In degree two each component is an even cycle and only the four-cycles contribute squares.

After removing $q-1$ complete components, side $d+m<2d$ forces connectedness. Complementation gives a degree-$m$ optimum on side $2m+3$. We claim that this inner optimum is
$$K_{m,m}\sqcup\overline P,$$
where the bar denotes bipartite complementation on side $d$. For $m=1,2,3$ the claimed graphs are a matching, two copies of $K_{2,2}$ and a six-cycle, and three copies of $K_{3,3}$, respectively. These are the unique optima. For $m\ge4$ it suffices to force one complete component, since the remaining side $m+3=d$ then reduces to $P$ by complementation. For $m=4,5$ use the [one-below](one-below.md) and [two-below](shortfall-two.md) results respectively. For $m\ge9$ use the [one-third theorem](Wanless-Third.pdf#page=1). The next calculation covers $m=6,7,8$.

Conversely every such inner optimum gives the same outer trace by reversing the construction. The inner trace is $2m^4-81+T(P)$, so the unique outer optimum has
$$T=qd^4+(d-3)^4+27(d-3)-\delta,\qquad C_4=\frac{T-nd(2d-1)}4.$$

### An independent two-deletion check on side $2k+3$

Write $k=m\in\{6,7,8\}$. The inner target is $2k^4+81+R$, with $R=81,84,99$ respectively. The deficit from $(2k+3)k^3$ is $D=486,864,1356$. Suppose a winner has no complete component. Use two heaviest-block deletions as in [Sections 2–4 of the shortfall-two proof](shortfall-two.md#2-the-deletion-calculation), at degree $k$ with final side three. Let $c,e$ be the first and second hole counts, $E_1,E_2$ the respective excesses over $k^4$ and $h=x+y-e$ the second change in missing degree.

By the kernel bound and the first-deletion estimate $E_1\le S(c)$,
$$1\le c\le\left\lfloor\frac D{(2k+3)k}\right\rfloor,\qquad e\le U(c)=\left\lfloor\frac{D+S(c)-k^2c}{(k+3)k-c}\right\rfloor.$$
Use the [first-deletion formula](shortfall-two.md#the-first-deletion) without the optional whole-line replacement. The first exterior has side $k+3$, so the bound $k-g$ there still applies. The final $3$ by $3$ matrix has $f=c+h-3(k-3)$ holes, giving $3(k-3)-c\le h\le e$. The first column of pairs below thus excludes $c=1$.

| $k$ | $(S(c),U(c))$ in order from $c=1$ |
|---|---|
| 6 | $(-79,7),(-100,6),(-63,6),(-40,6),(5,6)$ |
| 7 | $(-119,10),(-168,8),(-147,8),(-100,8),(-60,8),(6,9),(49,9)$ |
| 8 | $(-167,12),(-252,11),(-255,10),(-176,11),(-145,10),(-84,10),(7,11),(56,11)$ |

In the second block, $x,y\ge h$ and each crossing matrix has only three exterior lines. Swapping a line into the block gives both internal hole degrees $a,b\le k-\lceil h/3\rceil\le5$. Conversely some internal line in each orientation has at least $\lceil e/k\rceil$ holes. Thus every exterior crossing degree is at most $G=k-\lceil e/k\rceil$.

Use the crossing estimate with $t=2$, $p=\min(a,3)$ and
$$W(a)=\max_{1\le g\le G}\left((2k-4a+p)g+2p\min(3,k-g)\right).$$
The exterior common-neighbor cap is $\min(3,k-g)$ here. At a hole let $\alpha,\beta$ be the ratios of internal crossing degrees to hole degrees. The upper bound for the hole term is
$$2k(a+b)-3ab+\alpha(W(a)+2ab)+\beta(W(b)+2ab)-4\alpha\beta ab.$$
This uses the summed slack correction $2ab$ in each orientation and bounds the hole trace contribution by $ab$. The expression is affine separately in each ratio. Maximizing over $1\le a,b\le5$ and the four corners gives $V$, the largest entry in the corresponding row of the last three columns.

| $k$ | $G$ | Neither active | One active | Both active |
|---|---|---|---|---|
| 6 | 5 | 57 | 114 | 117 |
| 7 | 6 | 69 | 147 | 161 |
| 7 | 5 | 69 | 138 | 144 |
| 8 | 7 | 85 | 184 | 215 |
| 8 | 6 | 85 | 173 | 193 |

Consequently $E_2\le e(V-4k^2+2e)+(e+h)^2$ using $4xy\le(e+h)^2$. If $f>0$, the final trace is at most $56$, the trace with one hole. Over $1\le e\le U(c)$ and $3(k-3)-c\le h\le e$, the largest values of
$$S(c)+e(V-4k^2+2e)+(e+h)^2-25[f>0]-R$$
are $-47,-11,-12$ respectively, contradicting optimality. The [integer check](../checks/shortfall_three_inner.py) reproduces both tables and these maxima. In particular the two largest cases $c=e=h=k$ for $k=7,8$ need the loss from a nonfull final matrix.

The [graph checks](../checks/shortfall_three_graphs.py) verify both shores and the trace of the recurrence for all 300 inputs $1\le k\le N\le24$. They also construct 126 graphs for $4\le d\le66$, $q=1,2$, count squares by row pairs and recover the decomposition. At $(d,q)=(4,1),(5,1),(6,1)$ they also check the bound and both directions of equality on 1, 8 and 8,787 representatives respectively, allowing repeated labelings.

## 8. What still fails for varying shortfall

The [uniform theorem](twenty-two.md) works for every $d\ge22s$. The two terminal bounds above use $s$ as a parameter. Taking $s=3$ closes all smaller degrees in that family, including the equality cases. This does not justify the general claim $b<3d$ for arbitrary remainders, or the stronger $b<2d$ or a sharp connected penalty.

In fact the very same comparison leaves a positive excess at $(s,d,Q)=(4,9,2)$. The first block can have 13 holes in the relaxation, giving $c=13$ and $S=260$. The terminal profile $e=h=17$ gives $f=10$, $P(f)=400$, $R=260$ and $E_0=493$. Thus the excess is $93$. The moving-group test is unavailable there. The `--boundary` control reproduces this maximum. These numbers describe necessary inequalities only. No graph attaining them is asserted. The [joint deficiency calculation](joint-deficiency.md) keeps this regression test and excludes the profile, along with the other six survivors at this degree and shortfall.

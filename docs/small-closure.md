# Small-degree inputs to the equality arguments

[Standalone calculation](../checks/small_closure.py)

This alternative check covers every order at degrees through ten and degree eleven on side 28. It avoids the paired interval transfer, the earlier numerical shortfall tables and any global bound on noncomplete components. The analytical inputs are the one-hole exclusion, signed quarter removal on its stated domain and the corrected crossing estimate.

## Reduction and enumeration

At degree $d$, delete complete components of an optimizer. With positive remainder $m$ the residual side is $Qd+m$. Suppose $Q\ge2$. Every $d$-square has at least two holes, by [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur). A heaviest one with $t$ holes gives $T\le(d^2-t)(Qd+m)d$ by padding neighborhoods. Writing $F$ for the trace of the construction and $D=md^3-F(d,m)$, optimality requires
$$
2(Qd+m)d\le D.
$$
This leaves exactly 332 starting triples across the 45 positive degree and remainder pairs with $d\le10$. For degree eleven on side 28 only $Q=2$ needs testing.

Use the [deletion states](multi-deletion.md#2-construction-and-reduction) with $k$ deletions remaining, deficiency $c$ and prior score bound $S$. For $P=(kd+m)d$ the current heaviest hole count is at most
$$
U=\lfloor(D+S-d^2c)/(P-c)\rfloor.
$$
The program checks $P>c$ and $4U\le d^2$ before applying [signed removal](quarter-removal.md) with ordinary bound $L(t,h)$. At the regular first step use every $2\le t\le U$, $h=t$, and take the smaller of $L(t,t)$ and the crossing bound below. At intermediate steps use every $\max(-U,2-2c,-c)\le h\le U$ and increase $S$ by $L(U,h)$, valid by monotonicity for either sign. Keep the largest score at each new deficiency $c+h$ and run each initial quotient separately.

At the last step take $2\le e\le U$ and orient to have $\max(0,e-c)\le y\le x\le e$. Put $h=x+y-e$, $f=c+h-m(d-m)$, ensuring $0\le f\le m^2$. Let $T_0$ be the largest trace of a binary $m$-square with $m^2-f$ ones. For every $m$ used here, enumerate all sorted row degrees with that sum. For row degrees in decreasing order $a_0,\ldots,a_{m-1}$ the largest trace is $\sum_i(2i+1)a_i^2$, since overlaps are bounded by the smaller row size and nested rows attain all bounds. Thus the prior score plus the last deletion score must reach $F(d,m)-T_0$. Test signed removal first. For $Q=2$, use the stronger first bound below and repeat the kernel and signed tests.

## Crossing bounds

Use the [summed correction and interpolation](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges). At a hole of degrees $a,b$ restrict $a+b\le t+1$. Let $u$ be the smaller of $d$ and the exterior side. For $G$ an upper bound on the exterior crossing degree on the column shore use
$$
W(a,b)=\max_{1\le g\le\min(G,d-b,t+1-a)}
\left[2(d-a)g+\min(a,u)(g+2\min(u,d-g))-2a(g-b)_+-\lambda g\right].
$$
If the crossing count is zero use zero on that side. Interchange $a,b$ for the opposite orientation. Call the two values $X,Y$. Over allowed $a,b$ maximize each of
$$
2d(a+b)-4ab+\min(ab,t)+iX+jY-4ijab
$$
for $i,j\in\{0,1\}$ to obtain $V_{ij}$.

For the first step set $u=d$, $G=d-\lceil t/d\rceil$ on both sides, $a,b\le d-1$ and $\lambda=0$. Both ratios equal one so the bound is $t(-4d^2+6t+V_{11})$. When $Q=2$ and the last $x,y,e$ are fixed, further cap both $a,b$ by $m+e-y$ since the first edges must meet shortages in the remaining matrix and $x\ge y$.

For the last step put $t=e$ and $u=m$. Enumerate the exact row and column maximum hole degrees $A,B$ with
$$
\lceil e/d\rceil\le A\le\min(d-\lceil y/m\rceil,m+e-x,e),\qquad
\lceil e/d\rceil\le B\le\min(d-\lceil x/m\rceil,m+e-y,e),\qquad
A+B\le e+1.
$$
Use $a\le A$, $b\le B$, exterior caps $G=\min(d-B,d-m+f,x)$ and $H=\min(d-A,d-m+f,y)$. The price restores at most $\lambda(P(x,G)+P(y,H))$, where $P(v,G)=\lfloor v/G\rfloor G^2+(v\bmod G)^2$ by concentrating to capacity, and $P(0,G)=0$. Add this to
$$
-4d^2e+2e^2+4xy+
\max_{z\in\{\max(0,h),y\}}
\{(z-h)V_{00}+(x-z)V_{10}+(y-z)V_{01}+zV_{11}\}.
$$
The two endpoints suffice by affinity in the real interpolation weight. Take the minimum for the whole block over $\lambda=0,\lfloor d/2\rfloor,d,2d$. A preliminary price-zero test enlarges the allowed $a,b$ to the two maximum endpoints and uses the two minimum endpoints in the exterior caps.

## Result and limits

Run `python3 -I -B checks/small_closure.py`. The terminal walk comparison excludes all 66,194 tested forward splits in the 332 small-degree inputs and all 2,457 in the degree-eleven input. These counts include earlier histories merged by deficiency within a single starting quotient.

Consequently every optimizer through degree ten has the complete components required by the recurrence. At a zero remainder equality in $T\le nd^3$ forces only complete components. At positive remainder the residual on side $d+m$ complements to degree $m<d$. Induction gives the unique Euclidean construction, including when the original quotient was one. The extra input forces a complete degree-eleven block on side 28. Its remainder on side 17 complements to degree six, already classified.

This supplies all small equality inputs of the five- and six-below proofs through the point where the dedicated inner comparisons begin at degrees ten and twelve respectively. The larger-degree reductions remain separate.

The same tests leave an excess of $+8$ at degree 11, remainder 4 and quotient 2 for $c=11$, $e=x=y=22$, $f=5$. The prior bound is 77, terminal bound 418, and required sum 487. This is a limitation of the relaxed bounds. It makes no assertion of a realizing graph.

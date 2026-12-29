# The maximum and all equality cases two below a multiple

[Integer comparison](../checks/shortfall_two.cpp) · [Quotient six](two-below.md) · [Large degrees](near-one.md) · [Verification](verification.md)

**Computer-assisted theorem for review.** Let $d\ge3$, $q\ge1$, $m=d-2$ and $n=qd+m$. Among simple $d$-regular bipartite graphs on $n$ vertices per shore, the maximum number of four-cycles is

$$\boxed{\frac{qd^4+m^4+8d-16-6[d\text{ odd}]-nd(2d-1)}4.}$$

There is exactly one maximizer up to permutations within each shore. Construct it as follows.

1. On side $d$ take as many disjoint $K_{2,2}$ as possible subject to leaving one six-cycle if $d$ is odd. Call this graph $P$.
2. Take the bipartite complement of $P$ on side $d$ and adjoin a disjoint $K_{m,m}$.
3. Complement the entire graph from step 2 on side $d+m$ and adjoin $q-1$ disjoint copies of $K_{d,d}$.

In particular every maximizer is disconnected for $q\ge2$. The part outside complete components has side **exactly** $2d-2$. This concerns the integer difference $d-m=2$. Multiplying both parameters changes that difference.

## 1. Reduction to a finite set of inequalities

Use ordinary counts throughout. For any binary matrix $M$ write $T(M)=\operatorname{tr}((MM^\top)^2)$. For a regular matrix of side $n$ and degree $d$, $T=4C_4+nd(2d-1)$. The trace is additive over components. Complementation at side $n$ changes the trace by $(n-d)^4-d^4$, since only the constant singular direction changes in absolute value.

A degree-two graph is a union of even cycles, each occupying at least two vertices per shore. Only the four-cycles contribute squares. Thus $P$ is the unique degree-two optimum, with one six-cycle forced in the odd case, and $T(P)=8d-6[d\text{ odd}]$. Consequently the construction attains trace

$$qd^4+m^4+R,\qquad R=8d-16-6[d\text{ odd}].$$

Strip all $K_{d,d}$ components of a maximizer. The remainder is optimal at its own side by additivity. Write its side as $Qd+m$, where $Q\ge1$ by regularity. We prove $Q=1$.

* If $d\ge200$, the [near-one theorem](near-one.md) applies since $m/d\ge99/100$. For $d=3$ use the [one-third theorem](Wanless-Third.pdf#page=1).
* Otherwise the [two-deletion argument](two-below.md) gives $Q\le5$. Suppose $2\le Q\le5$. The [one-hole repair](two-below.md#1-a-one-hole-block-cannot-occur) and the absence of complete components imply that **every** $d$ by $d$ submatrix has at least two holes. This persists when rows and columns are deleted.

Sections 2–5 give a finite contradiction for these $196\cdot4$ pairs. Section 6 classifies the last component once $Q=1$.

## 2. The deletion calculation

At each of $Q$ steps delete the rows and columns of a $d$ by $d$ block $B$ with as many ones as possible. Write

$$M=\begin{pmatrix}B&X\\Y&C\end{pmatrix},\quad F=J-B,\quad
e=|F|,\quad x=|X|,\quad y=|Y|,\quad h=x+y-e,\quad
E=T(M)-T(C)-d^4.$$

Here $J$ is all ones and $|\,\cdot\,|$ counts ones. With $k$ deletions left including the current one, the side is $N=kd+m$ and the missing degree is $c=Nd-|M|$. It becomes $c+h$. Since each line has degree at most $d$ and the total shortage on each shore is $c$,

$$\max(0,e-c)\le x,y\le e,\qquad \max(-e,e-2c)\le h\le e.$$

Use the construction at side $Qd+m$. Its deficit from $(Qd+m)d^3$ is $D=md^3-m^4-R=6dm^2+6[d\text{ odd}]$. Suppose $S$ bounds the sum of the preceding $E$ from above. The current matrix then satisfies

$$Nd^3-D-S\le T(M)\le(d^2-e)(Nd-c).$$

Indeed each entry of $K=MM^\top M$ counts edges between two neighborhoods that can be padded to $d$ lines each, hence is at most $d^2-e$. Sum over ones. For $Nd>c$ this gives

$$e\le U=\left\lfloor\frac{D+S-d^2c}{Nd-c}\right\rfloor.$$

The program checks $Nd>c$ and, whenever $U\ge2$, $4U\le d^2$. Thus the [quarter-removal lemma](quarter-removal.md) gives

$$E\le L(e,h):=\begin{cases}
\lfloor (2d^2+4e)eh/d^2\rfloor & h\ge0,\\
2(d^2-e)h & h<0 .
\end{cases}$$

Both branches are nondecreasing in $e$ at fixed $h$. The first and last steps will use additional bounds.

## 3. Counting the crossing walks

At a hole $ij$ write $a,b$ for its row and column degrees in $F$. Write $p_i$ for the degree of row $i$ in $X$, $q_j$ for the degree of column $j$ in $Y$. We have $a+b\le e+1$ by counting the union of the two lines, and $p_i\le a,\ q_j\le b$. As in the [first-deletion expansion](one-below.md#2-the-first-deletion),

$$T(B)-d^4\le -4d^2e+2e^2+\sum_{ij\in F} B_0(a,b),\qquad
B_0(a,b)=2d(a+b)-4ab+\min(ab,e).$$

Indeed expand $J-F$ and bound the trace of $F$ at each hole by the smaller of its endpoint rectangle and its total edge count. Also
$$E=T(B)-d^4+2\sum_X J_X+2\sum_Y J_Y,\qquad J_X=K_X-XX^\top X/2,$$
with $K_X$ the corresponding block of $K$, and likewise for $Y$. This counts walks with two crossing positions and corrects the ones with four crossing positions.

At an edge $iz$ of $X$ let $g$ be its column degree in $X$ and put $p=p_i$. Let $l$ denote the side of $C$. In $2J_X$ the three terms $2BB^\top X$, $2XC^\top C$ and $XX^\top X$ have combined upper bound

$$2(d-a)g+2p\min(l,d-g)+pg.$$

The second term counts common neighbors in the exterior. The remaining mixed term is $2BY^\top C$. Summed in **both** orientations it costs at most
$$4xy-4\sum_{ij\in F}p_iq_j.$$
Indeed count pairs of crossing edges, dropping the exterior adjacency test and retaining the internal one. In a single orientation on a particular edge of row $i$ it costs at most $2y-2\sum_{j:\,ij\in F}q_j$.

For $t=0$ or $2$, we can subtract $tag$ at each edge of $X$ and restore $t\sum_{ij\in F}p_i b$ in total. To see this, the slack before doubling in the first term is $(BF^\top X)_{iz}$. Summed over $iz\in X$, replacing $B$ by $J-F$ gives at least
$$\sum_{iz\in X}a_i g_z-\sum_{ij\in F}p_i b_j.$$
At each $z$ the positive part sums the hole degrees of every neighbor $g_z$ times. For the subtracted part drop the requirement that the other row also meets $z$ in $X$. The transpose holds for $Y$. This is an aggregate inequality.

### The first deletion

Here $h=e$ and $p_i=a,\ q_j=b,\ x=y=e$. Transpose to put a maximum hole degree on a row. If that maximum is at most $d/2$, use $t=2$ and $a,b\le\lfloor d/2\rfloor$. Otherwise use $t=0$ and $a,b\le d-1$. The last bound follows because both crossing matrices are nonempty and swapping a line cannot improve $B$.

Pair the holes in each row with its crossing edges, and do the same separately on each column. Put $G=d-\lceil e/d\rceil$. For the $X$ edge paired to a hole we have
$$1\le g\le g_X=\min(e+1-a,d-b,G).$$
The first cap counts the union of two lines of $X$. The others follow by swapping the exterior column against an internal one of largest hole degree. For $Y$ use $g_Y=\min(e+1-b,d-a,G)$, further capped by $\lfloor(d-1)/2\rfloor$ when $t=0$, by the orientation of the maximum.

Use $d-g$ for the exterior bound and $ab$ for the trace term at a hole. The resulting line contribution, including the mixed term, is
$$W(a,b,z)=2da+\max(w,wz)+tab+2e-2ab,\qquad w=2d-(3+t)a.$$
Indeed the mixed bound summed on the row is $2ae-2a\sum_{j:\,ij\in F} b_j$. Its distribution as $2e-2ab$ per hole holds after summing the row.

When $t=0,\ e\ge d,\ a\ge d-2$, **replace the entire line's formula** by $W(a,b,z)=2(d^2-e)-a$. This follows from $K_X\le d^2-e$ and $(XX^\top X)_{iz}\ge a$ by repeating row $i$. The choice is constant on the row. Taking the smaller expression independently at each hole would not follow from the summed mixed bound. Apply the same rule to columns.

Thus an upper bound for $E$ is $e$ times the maximum over both cases and allowed $a,b$ of
$$-4d^2+2e+2d(a+b)-3ab+W(a,b,g_X)+W(b,a,g_Y).$$

## 4. The last deletion

Now $l=m=d-2$. Put $H=2m$. There are $f=c+h-H$ holes in $C$. The loss from its full trace $m^4$ is at least
$$P(f)=\max(2m^2f-f^2,\,4m^2 f-2m(f^2+f)-2f^2+3f).$$
For the first bound use $T(C)\le |C|^2$ by singular values. For the second expand in its holes as in Section 3. The two incident hole degrees sum to at most $f+1$ at each hole, and their product is at least one.

Transpose again so that a maximum hole degree of $B$ occurs on a row. Consider three cases labelled by $A$. The case $A=m$ means the maximum is at most $m$, while $A=d-1,d$ are exact maxima. In every case $a,b\le A$. For the two exact cases every exterior row has degree at most $d-A$ in $Y$ by swapping. Thus
$$\max(0,h,e-c)\le y\le m(d-A),\qquad 4xy\le (e+h)^2-I^2,$$
where $I=\max(0,e+h-2m(d-A))$. In the first case simply take $I=0$ and omit the test on $y$.

At a hole set $\alpha=p_i/a,\ \beta=q_j/b$. These ratios are in $[0,1]$, with $\sum_F(\alpha+\beta-1)=h$. A crossing edge in $X$ has $1\le g\le\min(d-b,2+f)$ by swapping and by counting the ones of $C$ in its column. For fixed actual $g\le d$ the unmixed estimate after subtracting $tag$ is increasing in $p$, with slope $2\min(m,d-g)+g$. Replace $p$ by $p_*=\min(a,m)$, **then** allow the cap on $g$ to increase. With the correction for the integrated slack, the line bound per unit of $\alpha$ is

$$U_t(a,b;G)=tab+2dp_*+\max\{w-2p_*,\,2w,\,Gw\},\qquad w=2d-2a-p_*-ta.$$

Keep only $w-2p_*$ in the maximum if $G<2$. The first choice is $g=1$, where the exterior has just $d-2$ rows. The other choices maximize the affine expression on $[2,G]$. If the cap is zero the line has no crossing edge and its ratio is zero. To pass from edges to holes, each of the $p_i$ edges satisfies the bound for each of the $a$ holes in the row before the $tab$ correction. Average over those holes, multiply by $p_i$ and restore the correction. This yields the factor $\alpha$.

Use $G=\min(d-b,2+f)$ on the row and the transposed formula on the column. In case $A=d-1$ use the stronger cap $1$ for the column contribution, by the bound on exterior rows in $Y$. Call the resulting line bounds $U_X,U_Y$. From Section 3 we obtain

$$ E\le -4d^2e+2e^2+(e+h)^2-I^2+
\sum_F[B_0(a,b)+\alpha U_X+\beta U_Y-4\alpha\beta ab].$$

For fixed $a,b$ the bracket is bilinear in $\alpha,\beta$ up to affine terms. Interpolate over the four corners. Let $V_0,V_1,V_2$ be upper bounds at corners with respectively zero, one and two active ratios, maximizing also over allowed $a,b$. Compute these by maximizing $B_0$, $B_0+U_X$ and $B_0+U_X+U_Y-4ab$. The middle maximum covers either orientation by symmetry when the stronger column cap is dropped there. Set $V'_1=\max(V_1,(V_0+V_2)/2)$. Interpolation through $V_0,V'_1,V_2$ is concave in the number of active ratios. Therefore the sum is at most

$$(e-|h|)V'_1+|h|\begin{cases}V_0&h<0,\\V_2&h\ge0.\end{cases}$$

Round this bound down since traces and the terms outside the sum are integers.

* For $4\le d\le10$ enumerate $1\le a,b\le A$ with $a+b\le e+1$ and use the better aggregate result for $t=0,2$ in each case.
* For $11\le d\le199$ use $t=0$, replace $\min(ab,e)$ by $ab$, and allow $G=2+f$ except for the stronger column cap $1$ above. Enlarge the domain to $1\le a,b\le\min(e,A)$. Each corner expression is separately convex on rectangles split at $a=m,b=m$. With the other argument fixed and $p_*$ on one affine piece, the line term is a maximum of affine expressions. It suffices to test $1,\min(e,m),\min(e,A)$ in each coordinate.

Take the largest of the upper bounds over the possible cases for $A$. Denote this last-deletion bound by $Z(c,e,h,f)$.

## 5. The finite comparison

Start with the single state $(c,S)=(0,0)$ and apply the following rules, decreasing $k$ from $Q$ to one. The invariant is that a putative optimum is represented by its exact $c$ and an upper bound $S$ for its accumulated excess trace. Discard states with $U<2$.

* At the first deletion use each $2\le e\le U$ and $h=e$. Update to $(e,\min(L(e,e),\text{first bound from Section 3}))$.
* At an intermediate deletion use each $\max(-U,2-2c,-c)\le h\le U$. Update to $(c+h,S+L(U,h))$. This covers every feasible $e$ by monotonicity. At each new missing count keep just the largest score. Enlarging $S$ can only enlarge the bound on $e$ and the available scores.
* At the last deletion enumerate $h$ as above, requiring $0\le f=c+h-H\le m^2$. If $S+L(U,h)-P(f)<R$ this case fails. Otherwise enumerate $\max(2,|h|)\le e\le\min(U,h+2c)$ and apply the same test with $e$ in place of $U$.

Any surviving path requires $S+Z(c,e,h,f)-P(f)\ge R$, by comparison with the construction. The [integer check](../checks/shortfall_two.cpp) gives the following results.

| Range or quantity | Result |
|---|---:|
| $4\le d\le199,\ 2\le Q\le5$ | 784 pairs |
| Pairs excluded before using $Z$ | 9 |
| Evaluations of $Z$ | 18,448,685 |
| Largest retained $S+Z-P-R$ | $-24$ at $(d,Q)=(5,2)$ |

A [second implementation](../checks/shortfall_replay.cpp) derives the heaviest-block bound by ceiling division, loops over the possible final missing entries, and enumerates all allowed line degree pairs and exterior degrees in the relaxed last-step calculation. It maximizes over the two extreme allocations of mass to the double corner. Indeed if that mass is $z$, the other corner weights total $e+h-2z$ at the single corners and $z-h$ at zero. Thus $\max(0,h)\le z\le(e+h)/2$ and the objective is affine in $z$. The two programs share the mathematical bounds. The build compares all 784 final rows, one maximum or early exclusion for each pair of parameters.

This is an exhaustive comparison of necessary scalar conditions. Its negative maximum excludes every such path and proves $Q=1$. The value $-24$ describes the retained comparisons only. It gives no sharp gap to the best connected competitor.

## 6. The remaining component

Once $Q=1$, the graph outside complete components has side $d+m<2d$, so is connected. Complementation there reduces the problem exactly to a degree-$m$ maximizer on side $2m+2$. Every maximizing choice works, since replacing this component by the complement of any better graph would strictly improve the trace.

For $d\ge8$ the inner remainder $2$ satisfies $2\le m/3$. The [one-third theorem](Wanless-Third.pdf#page=1) gives one complete $m$-block and, on side $m+2=d$, the complement of a degree-two optimum. The small cases give the same description.

* At $d=3$ the inner graph is a matching. At $d=4$ it consists of three complete degree-two blocks.
* At $d=5$ apply the [one-below theorem](one-below.md) to degree three at side eight. Its component on five vertices per shore is the complement of $K_{2,2}\sqcup C_6$.
* At $d=6$ use $Q=1$ already proved above for degree four at side ten. Its remaining side six becomes degree two by complementation.
* At $d=7$ the inner problem has degree five at side twelve. The proposed construction there has trace $2\cdot5^4-2^4+T(P)=1284$ and deficit $216$. Suppose a winner has no complete block. Applying the kernel bound of Section 2 and the one-hole repair gives $2\le e\le3$. The first estimate in Section 3 gives $-48,-21$ respectively, as verified in the program. The new side is seven, $c=e$, and the next hole count is at most three in either case since
  $$\left\lfloor\frac{216-48-50}{35-2}\right\rfloor=
  \left\lfloor\frac{216-21-75}{35-3}\right\rfloor=3.$$
  The terminal side two needs missing degree at least six. Thus $c=3$ and the second step must have $h=e_{\rm second}=3$. The signed removal estimate gives at most $\lfloor62\cdot9/25\rfloor=22$. Including the terminal trace gives at most $2\cdot5^4-21+22+16<1284$, a contradiction. The remaining side seven reduces to degree two by complementation.

This proves both directions of the equality statement.

## 7. Reproduction

[Direct graph controls](../checks/shortfall_graphs.py) construct 172 examples, checking the degrees, component counts, actual four-cycle counts and reverse decomposition. They also use [row and column symmetry reduction](../checks/component_deficit.py) to exhaust the four pairs $(d,q)=(3,1),(3,2),(4,1),(5,1)$. Every maximizer encountered passes the structural test. The 1,390 representatives can include several labelings of the same graph.

Run `make shortfall-two` for the finite comparison. The general removal lemma, the quotient-six argument, the near-one theorem and the one-third theorem are mathematical inputs. This proof is separate from the earlier interval certificates and has not been formalized in Lean.

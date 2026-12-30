# A bound for an arbitrary deletion history and a test on its remaining degrees

[Signed removal](quarter-removal.md) · [Repair](multi-deletion.md#4-the-last-two-steps-and-a-repair) · [Control calculations](../checks/deficiency_growth.py) · [Verification](verification.md)

**Results for review.** Work with ordinary counts. Let $T(M)=\operatorname{tr}((MM^\top)^2)$ for a binary matrix. Write $\mathcal M(n,d)$ for the maximum of $T$ at regular degree $d$ on side $n$, with $\mathcal M(n,0)=0$. Take an optimizer on side $Qd+m$, $Q\ge2$, $0<m<d$. This can in particular be the remainder after stripping complete components. Successively remove the rows and columns of a heaviest square of side $d$ until the side is $d+m$.

At **every prefix** let $c=Nd-|M|$ be the deficiency of the remaining matrix $M$ of side $N$. Let $S$ be the actual trace removed, minus $d^4$ per deletion. Put $A=d^2$. Then
$$
\boxed{ S\le \min\left\{\frac{60}{121}Ac,\ 2c^2+\frac{16c^3}{3A}\right\}. } \tag{1}
$$
The second bound can be useful when $c$ is small even if it has previously been much larger. This estimate is uniform in the original quotient and remainder.

At the final side $d+m$ a further consequence holds. Suppose $k\ge1$, $m-k\ge3d/4$ and $c\le kd$. Write $r_i,t_i$ for the remaining row and column degrees, sorted separately in increasing order. Then
$$
\boxed{\sum_{i=1}^k(r_i+t_i)>\frac{kd}{4}+\frac23(kd-c),\quad r_k+t_k>(\sqrt{7}/2-1)d.} \tag{2}
$$
The proof gives a test at other parameters, including smaller remainders under an explicit smaller-degree hypothesis. These are necessary conditions on an optimizer. They leave open the possibility of a large noncomplete component.

## 1. The score over a whole history

Set $v=m/d$. The initial trace is at least $Qd^4+m^4$ by the [recursive construction](multi-deletion.md#2-construction-and-reduction). Write $D=md^3-m^4$. Before each of the $Q-1$ deletions, $N\ge2d+m$ and
$$
D < (2A/11)Nd.
$$
Indeed $9v-11v^4$ takes its maximum on $[0,1]$ at $v=(9/44)^{1/3}$, with value $27v/4<4$ since $9/44<(16/27)^3$.

Suppose $S\le (60/121)Ac$, true initially. A heaviest square with $t$ holes gives
$$
A Nd-D-S\le T(M)\le (A-t)(Nd-c).
$$
The upper bound sums the sizes of neighborhood rectangles at each edge and pads them to side $d$. The lower bound is positive since $c\le Nd$. Rearranging gives $t\le D/(Nd)<2A/11$, using $A-60A/121>2A/11$.

Let $c'=c+h$ after the step. The two forward crossing counts each lie between $t-c$ and $t$, and sum to $t+h$. In particular $t\le c+c'$. By [signed removal](quarter-removal.md) the step score $E$ satisfies
$$
E\le\begin{cases}
(2t+4t^2/A)h & h\ge0,\\
2(A-t)h & h<0 .
\end{cases}
$$
Both imply $E\le(60/121)Ah$, so the induction continues. The last square on side $d+m$ has not been removed. Its hole count need not obey the same bound.

Put $P(z)=2z^2+16z^3/(3A)$, $U=2A/11$. Use $P$ up to $U$ and its tangent line above $U$, writing $\widetilde P$ for this function. It is convex with derivative bounded by $152A/121$. For $h<0$ the slope $2(A-t)\ge18A/11$ exceeds this derivative, so $E\le\widetilde P(c')-\widetilde P(c)$. For $h>0$ and $c'\le U$ use
$$
P(c')-P(c)=\left(2(c+c')+4(c+c')^2/A\right)h+\frac{4h^3}{3A}.
$$
This covers the step because $t\le c+c'$. For $h>0$ and $c'>U$ the secant slope is at least $P(U)/U\ge60A/121$ by convexity. At zero increment $E\le0$. Summing proves (1) since $\widetilde P\le P$.

## 2. Removing low-degree lines before repair

Suppose the current side is $d+m$. Choose any $k$ rows and any $k$ columns, $1\le k\le m$, and write $r_i,t_i$ for their respective degrees before removing them. Put
$$
L=\sum_{i=1}^k(r_i+t_i),\quad V=\sum_{i=1}^k(r_i^2+t_i^2),\qquad z=c-kd+L.
$$
After removing these lines the deficiency is $a=z-I$, where $I$ counts entries equal to one at their intersections. Hence $0\le a\le z$.

The loss from deleting a row of degree $r$ is at most $(2d-1)r^2$. In fact the sum of codegrees against this row is at most $dr$, each is at most $r$, and the diagonal contribution $r^2$ occurs only once. Use the transpose for columns, whose degrees can only have decreased. Thus the trace lost is at most $(2d-1)V$.

Repair the smaller square to regular degree $d$. Each operation from [the repair proof](multi-deletion.md#4-the-last-two-steps-and-a-repair) deletes at most one edge and increases two deficient degrees by one. This works at any deficiency. The trace loss is at most $4d^2$ per unit since at most $(d-1)^2$ four-cycles disappear. If $e$ is the original heaviest-square hole count on side $d+m$ and $z\le d$, use the more precise cost
$$
C(z,e)=\max_{0\le a\le z}a\left[4((d-1)^2-e+2(a-1))_+-4(d-a)-1\right].
$$
The smaller square inherits the same lower bound on holes. Including $a=0$ covers repairs that increase trace. In general put $C(z,e)=4d^2z$ for $z>d$. Always $C(z,e)\le4d^2z$.

An optimizer has at least the trace of $Q-1$ complete components and a regular optimizer on side $d+m$. The repaired square has at most the optimal trace at its own order. Consequently
$$
\boxed{\mathcal M(d+m,d)-\mathcal M(d+m-k,d)
 \le S+(2d-1)V+C(z,e).} \tag{3}
$$
Any upper bound on $S$ may be used here. This is also valid for a history of length one.

## 3. A lower bound on the cost of reducing the order

For a single step from $d+j+1$ to $d+j$ assume $d/2\le j<d$. Put $p=d-j$. Suppose a degree-$j$ optimizer at side $d+j=2j+p$ can be chosen with a complete $j$-block. Then by complementation
$$
\mathcal M(d+j,d)=d^4+j^4-p^4+\mathcal M(d,p).
$$
Indeed separate the complete block after the first complement, then complement the degree-$j$ remainder on side $d$. At $j+1$ the corresponding construction gives a lower bound without any classification.

Delete a perfect matching of a degree-$p$ optimizer on side $d$. Such a matching exists by the neighbor-set condition, since each set of rows sends $p$ edges per row to columns of capacity $p$. Deleting the matching destroys at most $d(p-1)^2$ four-cycles. For a regular matrix of degree $p$ on side $d$, the trace is $4C_4+dp(2p-1)$. Hence
$$
\mathcal M(d,p)-\mathcal M(d,p-1)\le4d(p-1)^2+d(4p-3)=d(2p-1)^2.
$$
The increase from side $d+j$ to $d+j+1$ is therefore at least
$$
(j+1)^4-j^4+p^4-(p-1)^4-d(2p-1)^2
=4d(j+1/2)(2j+1-d)+d.
$$
Let $a_0=(m-k)/d\ge1/2$ and $x=k/d$. If the complete-block hypothesis holds at $m-k\le j<m$, sum the last bound over these $k$ steps. The means of $i+1/2$ and $(i+1/2)^2$ for $0\le i<k$ are $k/2$ and $k^2/3-1/12$. Thus
$$
\boxed{\frac{\mathcal M(d+m,d)-\mathcal M(d+m-k,d)}{kd^3}
 \ge 4a_0(2a_0-1)+(8a_0-2)x+\frac83 x^2+\frac{1}{3d^2}.} \tag{4}
$$

For $a_0\ge3/4$ the hypothesis follows from the [one-third theorem](Wanless-Third.pdf#page=1) at every required $j$. More generally it holds for $a_0\ge1/2$ in a **least-degree counterexample to full disconnection**, since $j<d$. This latter reduction uses minimality for the stronger assertion that an optimizer at side at least $2j$ contains a complete component. Minimality for $b<3d$ alone would not suffice.

## 4. Consequences for the deficiency distribution

In the setting of (2) we have $x<1/4$. The right side of (4) is at least $3/2+4x+8x^2/3$. The corresponding prior contribution is at most $2x+16x^2/3$ by (1). Since $2x-8x^2/3>0$, inequality (3) forces
$$
(2d-1)V+4d^2(c-kd+L)>\tfrac32kd^3.
$$
Use $V\le dL$ to obtain the first part of (2). For the first $k$ lines on each shore let $w=(r_k+t_k)/d$. Then $L\le wkd$, $V\le w^2kd^2$ and $c\le kd$. Hence $2w^2+4w>3/2$, giving the second claim.

The [joint repair inequality](indirect-repair.md) gives a lower bound on the combined second moment of the remaining shortages. The remaining issue for $b<3d$ is to handle histories with at least two prior deletions when the shortages are spread out or when (4) is weak. At small fixed shortfalls one can also evaluate (3) with exact smaller-order optima. The general assertions here depend on the analytic removal and one-third arguments. They require mathematical review.

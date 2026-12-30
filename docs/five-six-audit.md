# Independent checks of shortfalls five and six

[Quarter check](../checks/quarter_audit.py) · [Alternative terminal estimates](terminal-audit.md) · [Small-degree argument](small-closure.md)

## The quarter cutoff

For the finite shortfall-five and shortfall-six comparisons, the signed removal lemma is only needed for deletions with at most one quarter of a square missing. The argument here verifies that hypothesis for every prior step and rules out the exceptional final hole counts by a direct repair. It uses no stored comparison rows or dynamic programming. It assumes the [signed removal lemma](quarter-removal.md) on its stated domain, the [one-hole exclusion](two-below.md#1-a-one-hole-block-cannot-occur) and the [repair inequality](multi-deletion.md#4-the-last-two-steps-and-a-repair).

## A bound on the accumulated score

Take a regular optimizer with no complete components on side $Qd+m$, $Q\ge2$, and put
$$
A=d^2,\quad w=\lfloor A/4\rfloor+1,\quad \alpha=A-w,\quad
n=(d+m)d,\quad D=md^3-F(d,m).
$$
Here $F$ is the trace of the Euclidean construction. With $k$ deletions left write $P=(kd+m)d$, $c=P-|M|$, and let $S$ be the sum of the previous trace increments beyond $d^4$ each. For a heaviest $d$-square with $t$ holes and deficiency increment $h$, the elementary kernel estimate gives
$$
AP-D-S\le T(M)\le (A-t)(P-c).
$$

We show $S\le\alpha c$ up to the last deletion. It holds initially. If $k\ge2$ then $P\ge n+A$ and $D<w(n+A)$. In fact $D/A^2\le v-v^4\le3/4^{4/3}<1/2$ for $v=m/d$. The trace lower bound is at least $wP-D>0$, hence $P>c$. Therefore
$$
t\le(D-wc)/(P-c)\le D/P,\qquad t\le U_*=\left\lfloor\frac{D}{n+A}\right\rfloor<A/4.
$$
For every scheduled pair the program checks
$$
(2A+4U_*)U_*/A\le\alpha\le 2(A-U_*).
$$
The signed removal bound $L(t,h)$ now implies $E\le\alpha h$ on both branches. For $h<0$ the larger slope gives the smaller upper bound. This proves the induction, and each earlier step contributes a nonnegative amount $\alpha h-E$.

If the final heaviest square has $e\ge w$ holes, its kernel estimate yields
$$
\sum_{\rm earlier}(\alpha h-E)=\alpha c-S\le D-wn.
$$
There is no application of signed removal to this final square.

## The first two contributions

For a regular first deletion with $t$ holes, both crossing matrices have $t$ edges. At each hole pair one crossing edge in its row and one in its column. Write $a,b$ for the incident hole degrees. Both lie in $[1,d-1]$ by swapping, and $a+b\le t+1$. At the paired row edge let $g$ be the crossing degree of the other endpoint. We have $g\le t+1-a$ by counting edges and $g\le d-b$ by swapping. The three unmixed terms in the [crossing expansion](shortfall-two.md#3-counting-the-crossing-walks) cost at most
$$
2(d-a)g+2a(d-g)+ag=2da+(2d-3a)g.
$$
The analogous column pairing interchanges $a,b$. Mixed terms cost at most $4t^2-4\sum ab$. In the internal expansion use $T(J-B)\le\sum ab$. Thus the program bounds the first increment $E$ by
$$
t\left[-4A+6t+\max_{a,b}\{4d(a+b)-7ab+W(a,b)+W(b,a)\}\right],
\quad
W(a,b)=\max_{1\le g\le\min(t+1-a,d-b)}(2d-3a)g .
$$
It takes the smaller of this and $L(t,t)$.

If a second preterminal deletion is needed, it can be subregular. Let its hole count be $t$ and its increment be $h$. At each crossing edge with degrees $p,g$ inside its crossing matrix, the corresponding internal hole degree is at least $p$. Hence its unmixed cost is at most
$$
2d(p+g)-3pg\le 2d(t+1)-3t,
$$
since $pg\ge p+g-1$ and $p+g\le t+1$. The same expression bounds $2d(a+b)-3ab$ at every hole. There are $t$ holes and $t+h$ crossing edges. The mixed count is at most $(t+h)^2$. This gives a second bound
$$
E\le -4At+2t^2+(2t+h)(2d(t+1)-3t)+(t+h)^2.
$$
Use its minimum with $L(t,h)$, ranging over $2\le t\le U_*$ and $\max(-t,t-2c)\le h\le t$, where $c$ is the first hole count.

## Exceptional counts

Run `python3 -I -B checks/quarter_audit.py`. Only three first steps can fit the budget $D-wn$. In each case $c=2$ and a second preterminal deletion already exceeds the remaining budget. Thus $Q=2$. The final kernel leaves the following possibilities.

| $d$ | $m$ | Remaining budget | Minimum second contribution | $e$ | Minimum repair margin |
|---:|---:|---:|---:|---|---:|
| 15 | 9 | 212 | 1,027 | 57 | 266 |
| 16 | 10 | 454 | 1,318 | 65, 66 | 318 |
| 17 | 11 | 568 | 1,680 | 73, 74 | 370 |

At $c=2$ the first bound is $-8d^2+36d-28$. The repair gain is at least $-8d^2+24d-38+8e$ for these inputs. Replacing the deleted block with a complete one and repairing the remainder therefore improves the trace by at least $8e-12d-10>0$. This contradicts optimality in all five cases.

The calculation checks the quarter cutoff and these exceptional counts only. The separate terminal estimates for $4e\le d^2$ and the all-degree reductions remain necessary.

## Direct tests of the walk estimates

The [matrix checks](../checks/intermediate_graphs.cpp) recompute trace by intersecting every ordered pair of rows. For degree three and side seven take a heaviest three-square with two holes. Up to permutations and transpose the holes share a row or are on a diagonal. For two single crossings choose which edges are present and whether their destinations coincide. For a line with two holes take crossing degrees zero through two. The exterior four-square is unrestricted before filtering, so its permutations absorb the choices of labels. Reject excess degrees and any heavier three-square.

Of 828,715 representatives including repeats, 300,151 have negative, 277,166 zero and 251,398 positive deficiency increments. There are 101,352 tests with a strictly partial ratio and 4,320 with a strict support restriction. Check both directions of the support inequality, the intermediate bound with and without the next square, and the linked first bound on the 92 regular representatives. Separately, 40,319 eligible four-squares pass the terminal tests at their actual trace.

For $26\le d\le29$ take $d-1$ full internal rows and a final internal row with one internal edge and $p=d-2+j$ exterior edges for $j=-1,0,1$. Add one crossing in the other direction on an unused exterior row. Place $d^2-\lfloor d^2/6\rfloor$ exterior edges on $d-1$ rows in the first $p$ columns, filling columns in order. With $k\ge1$ of the full rows and $l$ internal columns a candidate square has at most $kl+(d-k)(d-l+\min(1,l))$ entries. For $k=0$ count all edges off the full rows. The program checks heaviness, degree caps, the trace change and strict improvement. On the first exterior column the [padded rectangle bound](shortfall-six.md) is attained and is strictly below $p(d-1)$ in all twelve examples.

## The finite comparisons

Run `make five-six-review` from the repository root. The [independent arithmetic and alternative terminal argument](terminal-audit.md) recover both support controls at degree thirteen and all 213 retained six-below rows from their parameters. The 102 outer degrees at shortfall five contribute $102(18-2+1)$ inputs. The five inner cases bring this to 1,739 including the duplicate $(10,5,2)$. This corrects the previous count 1,841. The programs already started at quotient two.

The original [second enumeration](shortfall-six.md#5-evidence-and-limits) checks completeness of the retained list. The alternative estimates use the same graph reductions. These are internal checks of arguments for review.

The [small-degree calculation](small-closure.md) checks 332 triples for degrees through ten and the degree-eleven input at side 28 independently of the previous finite tables. It retains a positive excess at a different degree-eleven input as a regression.

# Adversarial checks of the four-below argument

[Theorem](shortfall-four.md) · [Source](../checks/four_audit/) · [Reproduction](verification.md)

These checks target the proof at `d9724b4`. Three fresh internal reviews examined the global reduction, the crossing-walk inequalities and the finite calculation separately. They found no counterexample or proof-breaking error. The arithmetic and enumeration tests below do not constitute formal verification or external review.

## 1. A different route to the finite comparison

The [first pass](../checks/four_audit/moved.cpp) starts with the trace of the construction and propagates **lower bounds on the trace still required**. It minimizes the required trace at each deficiency and runs each initial quotient separately. It enumerates final hole counts before final losses. It groups surviving hole counts by final square loss parameter $f$, then retests individual values. This avoids the published interval bisection.

For the [moving calculation](../checks/four_audit/moved.hpp), take both orientations. Use the two rectangle hole totals $U,V$ directly. The two minimum hole counts, the maximum total and the two signed difference bounds give five half-planes. Evaluate all feasible pairwise intersections of boundary lines. The determinants have absolute value one or two, so doubling both coordinates suffices. For $w=x+y$ the relaxed crossing maximum is at $x=w/2+(a-b)/8$.

The [second pass](../checks/four_audit/tail.cpp) scans both orders of the crossing counts, the allowed degrees, and integral interpolation endpoints and intermediate values. It computes the packing maximum recursively by assigning one degree at a time. It represents an unavailable maximum explicitly. Dropping only the support constraint must preserve all 20 nonnegative comparisons.

| Quantity | Count |
|---|---:|
| Starting quotient cases, including the repeated inner input | 1,057 |
| Intermediate transitions | 212,458,218 |
| Moving comparisons in batches | 256,701 |
| Individual moving comparisons | 2,424,764 |
| Inputs to the coarse test | 157,507 |
| Detailed rows | 1,105 |

All detailed rows agree byte for byte with the two earlier programs. The 166 summary rows in the original comparison cover 165 distinct triples. Degree 8 with shortfall 4 and quotient 2 occurs both as an outer case and an inner case. Neither occurrence yields a detailed row.

## 2. Checking the summation in the walk correction

For a fixed exterior column $z$, put $g=g_z$ and $t_j=\sum_i X_{iz}F_{0,ij}$. In [equation (1)](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges), the left side at this column is $\sum_j(g-t_j)^2$. The right side is $\sum_j(g(g-t_j)-t_j(g-b_j)_+)$. The exact difference is
$$
\sum_j t_j(\min(g,b_j)-t_j)\ge0.
$$
The summation is essential. For example take the rows of $B$ to be `100`, `011`, `111`, and the column of $X$ to be `110` in row order. The first edge alone has left side 1 and right side 0.

The [paired census](../checks/four_audit/paired.cpp) enumerates small regular matrices, with repeated representatives allowed. Sorting row masks and choosing the least extension under permutations of still identical columns preserves a lexicographically least representative of each class. For each tied heaviest first square with a hole it checks every tied heaviest second choice. It computes the actual interpolation mass using a common integer denominator.

| $(d,m)$ | Paired choices |
|---|---:|
| $(2,1)$ | 30 |
| $(3,1)$ | 2,729 |
| $(3,2)$ | 48,078 |
| $(4,1)$ | 4,294,289 |

Of the 4,345,126 choices, 3,269,775 have nonintegral interpolation mass. The support cap is below $d-1$ in 275 choices and attained in 135 of those. A separate [degree-five example](../checks/four_audit/unsaturated.py) has $m=1,c=2,e=3,x=3,y=2,h=2$. The first row has two holes. The cap $m+e-h=2$ is sharp, so replacing it by $m$ at an unsaturated deletion would be false.

## 3. The small dependencies

The [small-case check](../checks/four_audit/small_cases.py) avoids the earlier shortfall-one, two and three numerical comparisons for the small inputs needed here. With no complete component and residual quotient $Q\ge2$, at least two holes are required in the first square. Thus $2(Qd+m)d\le D$. This rules out $(d,m)=(3,1),(4,1)$ immediately. The remaining ten residual inputs in the script are excluded by the regular first bound with price zero and cap $d-1$, signed quarter removal and the coarse last bound. Each deletion still needs the analytic estimates of the paper. This control does not replace the large-degree or general one-third arguments.

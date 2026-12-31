# Internal review of the interval through three fifths

[Proof](three-fifths.md) · [Growth](quotient-growth.md) · [Certificates](../intervals/quotient-two/README.md)

Three fresh internal reviews challenged the [merged revision](https://github.com/DiscreteAlias/wanless-squares/commit/8028d3633f26ce5b7e21243dc1ad62d7fe5ae4cc). The reviewers found no invalidating error. The following points were checked because a wrong sign, missing hypothesis or mistake about the size of a cut could survive a successful numerical replay. External mathematical review remains open.

## 1. Deletion and sampling

For the [sharper deletion price](hole-slope.md) the saving at a high exterior column is an aggregate. At a fixed such column of mass $g$, let $L$ be the neighboring rows with hole degree $a_i\le2/5$. Then
$$
 |L|\int a_k X_{kz}\ge g\int_L a_i .
$$
This follows by ordering the degrees among its neighbors. For the subtracted common-hole term one can discard the exterior column indicator, giving a lower bound on the total saving of $\int_L(a_i g-\int_{H_i}b_j)$. On these rows $c(a_i)=1$. Converting to hole averages only after that summation gives the correction $a(g-b)$. This check does not assume an individual slack lower bound at each exterior edge.

Run `make review-three-fifths`. The [scalar replay](../checks/cut_audit/homogeneous.py) uses products of homogeneous powers at fixed degrees $(3,3,5)$, all four ratio corners and 128 initial cases per price. It verifies both split orders, giving 201 and 173 patches through $27/250$, then 160 and 148 through $1/8$. Patch counts change with the order, degree convention and use of symmetry. At negative deficiency increments one must use the other signed price when charging a prefix at its maximum.

The [standalone sampling replay](../checks/cut_audit/sampling.py) reads only the test and witness JSON files. It checks the old pattern and the fresh draw indices, generates orbits by adjacent row and column swaps and transposition, then counts labeled outcomes. It multiplies linear endpoint factors in homogeneous coordinates. It shares no verification modules with either earlier implementation. The numerical inputs and their probabilistic interpretation are common.

All 65,536 words form 192 orbits. Across 506 segments and 889 combinations of segment and parameter corner, all 1,706,880 coefficients are positive. All ten floors match. The input has 91,965 nonzero entries including 3,560 negative edge weights. On the four outside pieces both the kernel and the edge tests use the same $u$, so neither block of weights varies in $u$. The chords minorize the proposed trace lower bounds and both changes of formula are present. The least scaled floor is 111,516,604 in `move`.

## 2. Smaller degree

The removed trace beyond one is subtracted when bounding the surviving trace from below. Both shortages have integral $u$ and the signed deficiency increment is $u$. In the complement expansion the discarded mixed term is $-3\int_Q fg$ after dropping one edge in the trace. In the open-walk count the discarded term is $+\int_A fg$. The signs work in opposite directions. The two-deletion budget is valid at the original prices even when a packed edge is subsequently erased, since the resulting linear change is signed. The two Gram squares cover all higher orders.

In the local example there are 408 choices for the middle hole. In the separate Hall example mixed competitors have at most 651 edges and wholly outside competitors at most 562. The heaviest square has 657. A complete packing need not exist. The [local controls](../intervals/quotient-two/repair.py) and the [2,272 constructive trials](../checks/cut_audit/packing.py) passed. These tests address different questions from the proof of extremality.

## 3. Parent cut

The grouping proof uses degrees at most one in the surviving rectangle and includes earlier shortages in the charge. The minimum sizes survive rounding since $d\ge3$. The bounds on the sum of negative offsets, diagonal cube cost and the two types of internal crossings apply at $p\le.02$ and $c+I\le.033$, covering the range of the proof. At zero movement the preliminary estimate uses $A_0$ itself, since two uncorrected half-degrees could sum to one.

The integer-side estimate requires the pointwise cap on $A_*$ and nonnegativity of $b_0$ and $\rho-b_0$. The proof through three fifths rechecks those hypotheses at $\gamma=.945$. The growth implication and the two endpoint estimates then force $p=c=0$. The audit uses the mathematical [grouping and charging argument](concentration.md), which has not been formalized in Lean.

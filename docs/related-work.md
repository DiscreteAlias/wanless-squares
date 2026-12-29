# Relation to other questions

[Overview](../README.md) · [Manuscript](Wanless-Third.pdf) · [Verification](verification.md)

## Wanless's square problem

I. M. Wanless, [Maximising the permanent and complementary permanent of (0,1)-matrices with constant line sum](https://doi.org/10.1016/S0012-365X\(99\)00048-5), *Discrete Mathematics* 205 (1999), 191–205. See [the author's PDF, §3, pp. 200–201](https://users.monash.edu.au/~iwanless/papers/complementDM.pdf#page=10).

The paper writes $k$ for the common line sum, called $d$ here. Conjecture 1 concerns a full block in every square-maximizing matrix. Lemma 4 explains the relation between a matrix and its bipartite complement. Iterating block removal and complementation leads to the more detailed recursive description in Conjecture 2.

### The size of the part outside complete components

Wanless already notes in section 3 that the complete-component assertion holds at large order for each fixed degree. The argument around (11) on p. 197 compares the four-cycle incidence of vertices in complete and other components. Our [common-neighbor calculation](component-deficit.md) gives a sharp aggregate inequality with equality cases and an explicit sufficient threshold $9d^5/[80(d-1)^2]$ for a complete component. At divisible side it also addresses the distinct question of prescribing the number of components. The [two-block argument](uniform-components.md) improves our sufficient order threshold to $.97d^2$. The [component comparisons](remainder-budgets.md) give further constraints at smaller orders. This description makes no claim of priority.

### Degree six

The [degree-six formalization](../degree-six/README.md) treats the square count $s(A)$ and its maximizing set. In the notation on p. 192, the graph has $n$ vertices per side. The [finite grid formulation](../degree-six/Wanless/Finite.lean) counts each four-cycle once. The main equality criterion uses independent row and column permutations. The [graph equivalence](../degree-six/Wanless/Cycles.lean) also permits graph isomorphisms that interchange sides. The [component and block theorems](../degree-six/Wanless/Paper.lean) give the complete-component assertion and the explicit recursive form for $k=6$. The [proof note](degree-six.md) spells out the case of a zero remainder separately to avoid any convention for an empty sequence of remainders. The permanent and complementary permanent do not enter this theorem.

### One-third bound

The uniform statement here concerns $q\ge2$ and $0\le3r\le d$ in $n=qd+r$. Applying it recursively requires checking the hypotheses again with the new degree and order. For instance, $d=11$, $r=3$ satisfies the hypothesis, but the degree-three complement has order 14 and remainder 2. The uniform theorem alone does not handle that next step.

### Further intervals

The [interval manuscripts](intervals.md) study additional remainders for Conjecture 1 and the induced recursion on the maximizers. The analytic arguments and earlier inputs need separate review. The exact computations at $3/8$ concern a relaxation of the sampling conditions and give no graph counterexample.

## Matching argument

Hengzhi He and Guang Cheng, [Fractional Triangle Decompositions at Partite Minimum Degree 4n/5](https://arxiv.org/abs/2609.31758), 2026, §§2–3.

Their use of a distinguished matching to normalize dual weights and bound the flow on other edges motivated pages 12–14. Here the objective is the fourth moment of a binary matrix, and the weighting uses a maximum-weight factor of degree $b$. The manuscript supplies the cut argument, expected weights and gain calculation it needs.

## Related public projects

- [The independent-set boundary](https://github.com/DiscreteAlias/independent-set-boundary) compares the number of independent sets of size $k$ in a regular graph and a graph missing one edge in its degree total. Its order $N$ counts vertices on both sides and is divisible by $2d$. In the present notation those orders always have $r=0$.
- [The matching boundary](https://github.com/DiscreteAlias/matching-boundary) compares numbers of matchings for a fixed edge count. Its [universal-period argument](https://github.com/DiscreteAlias/matching-boundary/tree/main/universal) uses regular four-cycle counts by residue. This is a related motivation for understanding which graphs maximize those counts.

This repository studies the four-cycle extremum itself. Neither boundary theorem is a premise. The references document the question and the method. They do not establish priority.

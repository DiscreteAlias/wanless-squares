# Four-cycles in regular bipartite graphs

For a simple $d$-regular bipartite graph with $n$ vertices on each side, which graphs contain the most four-cycles? In the binary adjacency matrix between the two parts, a four-cycle is a two-by-two all-ones submatrix, called a **square**.

[Degree-six proof](docs/degree-six.md) · [Lean source and checks](degree-six/README.md) · [One-third manuscript](docs/Wanless-Third.pdf) · [Interval papers](docs/intervals.md) · [Verification](docs/verification.md) · [Related work](docs/related-work.md)

**Status · 30 December 2026.** The result for degree six is proved in Lean 4.19.0. For general degree the [assembled proof through eight elevenths](docs/eight-elevenths-range.md) covers every quotient $q\ge2$ and every remainder $0\le r/d\le8/11$. With the shortfall theorems this gives all orders through degree 29. The [component count](docs/component-pairs.md) also gives at most two noncomplete components at **every** remainder. These are computer-assisted arguments for review. The assembled proof avoids the missing historical Bridge and Path computations. External mathematical review is pending. The unrestricted problem remains open.

| Question | Where to start | Reproduction |
|---|---|---|
| How much of a maximizer can lie outside complete components? | [Quadratic bound at every remainder](docs/uniform-components.md) · [Local edits](checks/uniform_components.py) | `make uniform-components` |
| All orders one below a multiple of $d$ | [Exact maximum and all equality cases](docs/one-below.md) · [Removal lemma](docs/quarter-removal.md) · [Fixed shortfalls](docs/near-multiples.md) | `make one-below` |
| Every quotient near the next multiple | [Uniform proof for $21/22\le r/d<1$](docs/twenty-two.md) | `make variable-shortfall` · `make outer` |
| Two below a multiple of $d$ | [Exact maximum and all equality cases](docs/shortfall-two.md) · [Quotient six](docs/two-below.md) | `make shortfall-two` · `make two-below` |
| Three below a multiple of $d$ | [Exact maximum and all equality cases](docs/shortfall-three.md) · [Old shortfall-four obstruction](docs/shortfall-three.md#8-what-still-fails-for-varying-shortfall) | `make shortfall-three` |
| Four below a multiple of $d$ | [Exact maximum and all equality cases](docs/shortfall-four.md) · [Joint support estimate](docs/shortfall-four.md#4-returning-the-final-support-constraint-to-the-first-step) · [Independent checks](docs/four-audit.md) | `make four-audit` |
| How do two successive deletions constrain one another? | [Joint deficiencies and every order $n=9q+5$ at degree nine](docs/joint-deficiency.md) | `make joint-deficiency` |
| What could accompany a large component? | [Order comparison and necessary size below $1.045d$](docs/mixed-pair.md) | `make mixed-pair` |
| How many noncomplete components can coexist? | [At most one below $2d$ and at most one above](docs/component-pairs.md) · [Exact enclosures](checks/component_pairs.py) | `make component-pairs` |
| Can components below $2d$ account for $b\ge3d$? | [Size comparisons and remainders](docs/remainder-budgets.md) · [Deletion tests](checks/remainder_budgets.py) | `make remainder-budgets` |
| Every remainder, and the exact cost of connectedness when $d$ divides $n$ | [Common-neighbor bound and all equality cases](docs/component-deficit.md) · [Enumeration](checks/component_deficit.py) | `make component-deficit` |
| Connected maximum and fixed component counts at large orders | [Recurrence and equality](docs/connected-period.md) · [Block tests](checks/connected_period.py) | `make connected-period` |
| Five below a multiple and all degrees through ten | [Exact maximum and equality cases](docs/multi-deletion.md) · [Constraints across multiple deletions](docs/multi-deletion.md#1-exact-constraints-for-several-deletions) | `make shortfall-five` |
| Six below a multiple and all degrees through sixteen | [Maximum, optimizers and intermediate deletion bound](docs/shortfall-six.md) · [213 retained comparisons](checks/six-below-detail.txt) | `make shortfall-six shortfall-six-audit` |
| How robust are the five- and six-below comparisons? | [Quarter cutoff, direct matrix tests and alternative estimates](docs/five-six-audit.md) | `make five-six-review` |
| How much trace can earlier deletions remove? | [Uniform score and residual degree bounds](docs/deficiency-growth.md) | `make deficiency-growth` |
| Seven below a multiple | [Maximum, equality, mixed walks and removal of two lines](docs/shortfall-seven.md) | `make shortfall-seven` · `make shortfall-seven-audit` |
| Every quotient through $r/d=8/11$ | [Full interval](docs/eight-elevenths-range.md) · [Joint repair](docs/joint-seven-tenths.md) · [Exact comparisons](intervals/joint-seven/) | `make joint-seven` |
| Every quotient through $r/d=2/3$ | [Two thirds](docs/connected-thirds.md) · [Complement repair](docs/repair-thirds.md) · [Exact comparisons](intervals/connected-thirds/) | `make connected-thirds` |
| Every quotient through $r/d=5/8$ | [Five eighths](docs/five-eighths.md) · [Growth on the upper half](docs/upper-growth.md) · [Exact comparisons](intervals/five-eighths/) | `make five-eighths` |
| Every quotient through $r/d=3/5$ | [Three fifths](docs/three-fifths.md) · [Growth at quotient two](docs/quotient-growth.md) · [Exact comparisons](intervals/quotient-two/) | `make quotient-two hole-slope` |
| Every quotient through $r/d=51/100$ | [Proof and dependencies](docs/coupled-cuts.md) · [Removal cost](docs/hole-slope.md) · [Exact witnesses](intervals/coupled/) | `make coupled hole-slope cut-audit` |
| Every quotient for $9/20\le r/d\le51/100$ | [Disconnection and all equality cases](docs/half-cut.md) · [Two exact replays](intervals/half-cut/) | `make half-cut supplier-loss` |
| Can a small cut persist in a least-degree counterexample? | [Descent to a smaller degree on $[1/3,3/5]$](docs/cut-descent.md) | `make supplier-loss` |
| What does it cost to concentrate shortages? | [Supplier overlap](docs/supplier-loss.md) · [Concentration and small cuts](docs/concentration.md) | `make supplier-loss` |
| Which deficiencies can survive regularization? | [Direct and indirect repair using both shores](docs/indirect-repair.md) | `make indirect-repair` |
| Every order at degree six | [Theorem and equality cases](docs/degree-six.md) | `make six` |
| All degrees through one third | [Paper](docs/Wanless-Third.pdf) · [Source](docs/Wanless-Third.tex) | `make replay` |
| Further intervals and connected competitors | [Results and dependencies](docs/intervals.md) · [Five sevenths](docs/Wanless-Five-Sevenths.pdf) | `make intervals` |
| Exact families at three eighths and two thirds | [Trace and every equality case](docs/three-eighths.md) · [Sharp terminal bound](docs/thirds-terminal.md) | `make three-eighths` |
| Eight elevenths from three eighths | [All quotients and scales](docs/eight-elevenths.md) · [Repair and certificate checks](intervals/eight-elevenths/) | `make eight-elevenths` |
| A neighborhood of three eighths | [Disconnection and recursive equality](docs/around-three-eighths.md) · [Interval witnesses](intervals/around-three-eighths/) | `make around-three-eighths` |
| $[3/8,2/5]$ and $[5/7,8/11]$ | [Two successive reductions with equality](docs/paired-transfer.md) · [Continuous comparisons](intervals/paired-transfer/) | `make paired-transfer` |
| What fails at three eighths | [Separating distribution](intervals/README.md#a-limitation-at-three-eighths) | `make interval-law` |

## Every order at degree six

Let $n=6q+r$ with $q\ge1$ and $0\le r<6$. The largest number of four-cycles is

$$
225(q-1)+M_r.
$$

| $r$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $M_r$ | 225 | 210 | 204 | 216 | 231 | 300 |

Every maximizer is obtained from the recursive matrix $E(n,6)$ by independent permutations of its rows and columns. In particular, every maximizer contains a $K_{6,6}$ component when $n\ge12$. For example, $n=16$ has maximum $225+231=456$. Without a complete component the count is at most 454.

This gives the degree-six case of the square problem in [Wanless (1999), Section 3](https://users.monash.edu.au/~iwanless/papers/complementDM.pdf#page=10). See the [six explicit final blocks](docs/degree-six.md#the-six-final-blocks) and the [finite statement](degree-six/Wanless/Finite.lean). The formalization checks both the matrix and graph conventions.

With Lean 4.19.0, Lake and Python 3.11+ available, run the following from the repository root.

```sh
make six
```

The [verification guide](degree-six/README.md) also gives a one-file check. The proof imports only Lean's bundled `Init` library. No numerical experiment is a premise.

## A zero cut through eight elevenths

For $q\ge2$ and $0<r/d\le8/11$ the [assembled proof](docs/eight-elevenths-range.md) gives exactly $q-1$ complete components in **every** maximizer. The remainder is the bipartite complement of any degree-$r$ maximizer on $d+r$ vertices per shore. Thus
$$
 \mathcal M(qd+r,d)=qd^4-r^4+\mathcal M(d+r,r)
$$
for the maximum ordinary fourth trace. At $r=0$ all $q$ components are complete. This gives a cut with zero crossings at sizes $(q-1)d,d+r$. A further recursive step still requires checking its own ratio.

The [step from $5/8$ to $2/3$](docs/connected-thirds.md) combines [two repair inequalities](docs/repair-thirds.md) to rule out positive crossing mass. It works directly on any maximizer. At $d=3m,r=2m$ the ordinary trace maximum is $(81q+18)m^4$ with a unique optimizer up to relabeling.

The [extension across $[2/3,5/7]$](docs/eight-elevenths-range.md) retains both savings on one repair and uses an earlier deletion to control a narrow deficiency range. At $d=10m,r=7m$ it gives the unique construction with trace $(10000q+2566)m^4$. The [paired theorem](docs/paired-transfer.md) takes the interval to $8/11$. Together with the [near-one theorem](docs/twenty-two.md) this leaves $(8/11,21/22)$ for uniform coverage. At degrees through 29 every ratio in that interval is already covered by shortfalls one through seven.

The [argument from $3/5$ to $5/8$](docs/five-eighths.md) crosses the sign change of $1-x-x^2$ by bounding the two orientations of crossing edges together. It uses [strict growth for every increment in the upper half](docs/upper-growth.md) and [eight exact comparisons](intervals/five-eighths/).

The [earlier assembly](docs/coupled-cuts.md#8-assembly-and-limits) reaches $51/100$. The extension to $3/5$ compares the smaller problem before and after removing a dense square. The remaining matrix has side below two in units of its degree. [A repair using up to two deletions](docs/quotient-growth.md#3-packing-and-a-repair-with-at-most-two-deletions) makes it possible to increase that degree even when a single switch cannot fill the selected pair of demands. The resulting growth inequality excludes a change of cut size in a maximizer.

## Complete components through one third

Write $n=qd+r$ with $0\le r<d$. A copy of $K_{d,d}$ uses every incident edge of its vertices, so a full $d$ by $d$ block is automatically a component. [Wanless's Conjecture 1](https://users.monash.edu.au/~iwanless/papers/complementDM.pdf#page=10) asks whether every maximizer contains such a component once $n\ge 2d$.

The manuscript gives a proof of the following partial result, uniform in both $d$ and $q$.

> If $q\ge 2$ and $3r\le d$, every maximizer contains **at least $q-1$ complete components** $K_{d,d}$. For $r>0$ the last component is the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per side.

If $r=0$, all $q$ components are complete. If $r>0$ divides $d$ in the stated range, the result determines the entire matrix up to independent permutations of rows and columns. At $r=d/3$, the last component is the complement of four copies of $K_{d/3,d/3}$.

## The first positive endpoint

Take $d=3$ and $n=7$. The proposed maximizer has a full three-by-three block and a four-by-four block missing a permutation matrix. They contribute nine and six squares, respectively. There are $\binom{7}{3}^2\,4!=29{,}400$ ways to choose the labelled matrix.

The [standalone enumeration](checks/seven.py) finds the maximum without assuming the theorem. It fixes the first row by symmetry, visits 3,152 multisets of the other six rows, then restores the multiplicities. The [full distribution](logs/seven.txt) accounts for **68,938,800 labelled matrices**. All 29,400 maximizers have a complete component.

## A packing bound at every remainder

For $q\ge3$, a maximizer has $q-2$ disjoint $d$ by $d$ blocks with **fewer than $0.452d^2$ missing entries in total**. The bound also applies to a matrix with at least the square count of the recursive construction on page 2. Page 16 gives a separate partition with few crossing edges. The two partitions can differ.

Even a small total deficit can leave a missing entry in every block. The bound by itself leaves the uniform problem above $r/d=1/3$ unresolved.

## Reading the one-third manuscript

| Pages | Main step |
|---|---|
| 2–7 | Select rectangles with possibly unequal sides and account for edges to previously removed groups. |
| 8–11 | Count walks crossing the partition, balance its sides and show that a nonempty cut can be improved. |
| 12–15 | Compare optimal moments on two oversized components by cloning a row and a column and filling missing entries by a flow. |
| 16–18 | Use a second selection rule to control the cost of resizing for arbitrary remainders. |
| 19 | Identify the remaining obstacles and review limits. |

## Reproduce the one-third checks

Run the arithmetic and the seven-by-seven census with Python 3.11 or later. Both use the standard library.

```sh
python3 -B verify.py
```

For the symbolic identities and seeded matrix experiments use Python 3.12 with the pinned dependencies.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py --full
```

The [verification guide](docs/verification.md) explains the four transcripts, their limits and the PDF build. To report a possible gap, open an issue with the page, equation and the step in question. A small matrix or a failed inequality is especially helpful.

## Six below a multiple

At $n=(q+1)d-6$ with $d\ge7$ and $q\ge1$, the [six-below argument](docs/shortfall-six.md) gives $q-1$ complete components and one component of side $2d-6$, unique up to permutations of each shore. A bound on crossing walks uses the density of the next square even after earlier deletions have left missing degrees. Run `make shortfall-six` to reproduce the finite calculation and a second check on all 213 comparisons that need the extra estimates. Run `make shortfall-six-audit` to regenerate the list independently.

For $n=(q+1)d-7$, $d\ge8$, $q\ge1$, the [seven-below proof](docs/shortfall-seven.md) gives $b=2d-7$ and a unique optimizer up to permutations. The argument counts missing mixed walks on both sides of the last cut. In the concentrated case it compares against an optimizer of smaller order. A separate [bound on the accumulated score](docs/deficiency-growth.md) holds uniformly through any number of deletions preceding the last square.

Combining the first six positive shortfalls with the one-third result and fourteen additional degree-remainder pairs gives [all orders for every degree through sixteen](docs/shortfall-six.md#4-equality-and-the-small-degrees). This computer-assisted result awaits external mathematical review. The [degree-six Lean proof](docs/degree-six.md) has its own target `make six`.

## Five below a multiple

For $n=(q+1)d-5$ with $d\ge6,\ q\ge1$, the [multi-deletion argument](docs/multi-deletion.md) gives $q-1$ complete components and a unique remaining component of side $2d-5$ up to relabeling. The finite checks compare 12,331 rows. At degree 13, removing the penultimate support cap leaves two nonnegative comparisons. Run `make shortfall-five`.

Together with the [one-third theorem](docs/Wanless-Third.pdf), the previous shortfalls and the [paired transfer](docs/paired-transfer.md) at $2/5$, this gives the recursive construction as the unique maximizer up to relabeling for **every order at degrees 1 through 10**. See the [induction](docs/multi-deletion.md#6-equality-and-scope). The general-degree arguments are computer-assisted and await mathematical review.

## Four below a multiple

For $n=(q+1)d-4$ with $d\ge5,\ q\ge1$, the [shortfall-four argument](docs/shortfall-four.md) gives $q-1$ complete components and a unique remaining component of side $2d-4$ up to relabeling. The proof uses the deficiencies after the first deletion to constrain the final square. Two calculations check 1,105 detailed profiles. Removing the support constraint leaves 20 profiles unresolved. Run `make shortfall-four`.

## Three below a multiple

At $n=(q+1)d-3$, $d\ge4$, $q\ge1$, the [shortfall-three proof](docs/shortfall-three.md) gives a unique maximizer up to permutations on either shore. It has $q-1$ complete components and one component of side $2d-3$. Its maximum square count is

$$\frac{qd^4+(d-3)^4+27(d-3)-\delta-nd(2d-1)}4,$$

where $\delta$ is $0,24,36$ at residues $0,1,2$ of $d$ modulo three. The proof uses the uniform theorem for $d\ge66$ and two implementations of a finite comparison below that threshold. Run `make shortfall-three` to reproduce the calculation.

## Uniformly near one

For $21/22\le r/d<1$ and every $q\ge2$, the [strengthened partition argument](docs/twenty-two.md) gives $q-1$ complete components in every maximizer. It reduces the remaining graph by complementation to degree $r$ at side $d+r$. This includes all scales, and is independent of the earlier interval certificates. The one-third theorem then reduces the remaining problem to degree $d-r$ on side $d$.

## One below a multiple

For every $d\ge2$ at $n=(q+1)d-1$, $q\ge1$, the [endpoint argument](docs/one-below.md) gives

$$\max C_4=\frac{qd^4+(d-1)^4+(d-1)-nd(2d-1)}4.$$

An optimizer consists of $q-1$ complete components and a unique remaining component of side $2d-1$, up to relabeling. The extra argument for this family uses [removal with up to one quarter missing](docs/quarter-removal.md) and a finite integer comparison.

## Two below a multiple

For every $d\ge3$ at $n=(q+1)d-2$, $q\ge1$, the [shortfall-two proof](docs/shortfall-two.md) gives

$$\max C_4=\frac{qd^4+(d-2)^4+8d-16-6[d\text{ odd}]-nd(2d-1)}4.$$

Every maximizer consists of $q-1$ complete components and one component on $2d-2$ vertices per shore, unique up to relabeling. The proof combines the near-one theorem for $d\ge200$, a signed deletion argument and an exact finite comparison. Run `make shortfall-two` with a C++17 compiler for both implementations and a comparison of every score. This target also runs in `make replay`.

## A bound for every remainder

For every degree and remainder the [two-block argument](docs/uniform-components.md) bounds the number $b$ of vertices per shore outside complete components by $b<.97d^2$. This forces a complete component at all orders $n\ge .97d^2$. The linear targets $b<3d$ (reduction to quotient two) and $b<2d$ (full complete-component assertion) remain open in general.

For an integer shortfall $s=d-r$ with $0<r<d$, the [fixed-shortfall bound](docs/near-multiples.md) gives $b\le(4s-1)d-s$. For example, at $r=d-2$ this reduces the problem to residual quotients at most six in every degree. The argument uses the signed removal lemma together with the two-block argument. At $r=d-2$ a [two-deletion comparison](docs/two-below.md) excludes quotient six. The [terminal estimate](docs/shortfall-two.md) completes this family.

In a maximizer [at most two components](docs/component-pairs.md) lie outside copies of $K_{d,d}$. At most one has side below $2d$ and at most one has side at least $2d$. The latter would have side [strictly greater than $30d/11$](docs/eight-elevenths-range.md#5-equality-and-consequences) and be optimal at its own order. Its [only possible companion](docs/mixed-pair.md) has side strictly between $d$ and $1.045d$. Thus to prove full disconnection it suffices to exclude a connected optimizer on side at least $2d$. A single large component or a mixed pair could still violate $b<3d$. Such a violation would require $b>41d/11$.

The [common-neighbor argument](docs/component-deficit.md) shows that every maximizing graph of degree $d\ge2$ has fewer than $9d^5/[80(d-1)^2]$ vertices per shore outside complete components. It forces a complete component at sufficiently large side, with an explicit threshold for every degree. It leaves smaller orders to be resolved.

At $n=qd$ the cost of requiring exactly $k<q$ components is $(q-k+1)(d-1)^2$ four-cycles. The unique form up to relabeling is $k-1$ complete components and one cycle of $q-k+1$ complete blocks with one edge per block redirected to the next. This is a counting proof for review. The finite checks cover every $2\le d\le n\le9$ up to permutations.

For fixed degree $d\ge3$ and $k$ components, the [recurrence proof](docs/connected-period.md) gives an exact increment $\binom{d}{2}^2-(d-1)^2$ in the maximum number of squares when the side increases by $d$, provided the larger side satisfies $n-(k-1)d\ge9d^5/[40(d-2)]$. The argument covers every remainder and describes all optimal extensions. For $k=1$ this is the connected problem. The initial values below the threshold still require separate analysis.

## Three eighths and two thirds

For $q\ge2$ and $t\ge1$, the [three-eighths argument](docs/three-eighths.md) gives a unique maximizing class up to independent row and column permutations at $n=(8q+3)t$, $d=8t$. Its fourth trace is $(4096q+180)t^4$. The extremizer has $q-1$ complete components. The smaller [two-thirds argument](docs/thirds-terminal.md) identifies the residual, using new certificates for the sharp comparison at side $8/3$.

One additional inequality for independent columns overcomes the obstruction in the earlier papers. [The checks](intervals/three-eighths/) cover the required deficit intervals and the equality calculation. Run `make three-eighths` with Python 3.11+ and Make. These are computer-assisted proofs for review. Both use analytic estimates from the earlier papers. They do not require the missing Bridge or Path numerical archives.

The [uniform extension](docs/around-three-eighths.md) covers $.37495\le r/d\le.37505$. Every maximizer has $q-1$ complete components and the complement of a smaller maximizer. The residual classification away from the center is recursive. Run `make around-three-eighths` for the additional interval checks.

## Eight elevenths

With $n=(11q+8)t$, $d=11t$, $q\ge2$ and $t\ge1$, the [eight-elevenths proof](docs/eight-elevenths.md) gives maximum trace $(14641q+4276)t^4$. The unique maximizing class consists of $q-1$ complete components and the complement of the three-eighths maximizer on $19t$ vertices per shore. The proof uses the exact smaller optimum and a bound on the cost of repairing a nearby graph. Run `make eight-elevenths` for the additional checks.

## Two successive reductions

The [uniform transfer proof](docs/paired-transfer.md) treats $3/8\le r/d\le2/5$ and $5/7\le r/d\le8/11$ at every quotient $q\ge2$. In the latter interval the ratio of the smaller problem runs over the former, so with $s=d-r$ the maximum fourth trace is

$$\mathcal M(n,d)=qd^4+r^4-s^4+\mathcal M(d,s).$$

Every maximizing choice at degree $s$ gives a winner by reversing both steps, and these are all the equality cases. The final smaller optimum may still be unknown. Use `make paired-transfer` for the 14 new comparisons and `make three-eighths` for the fixed-side numerical input. The intervening ranges have separate dependencies.

## Proposed extension to the middle remainders

The [three later papers](docs/intervals.md) study when a maximizing graph must split into $q-1$ complete components and one residual component. They propose that this holds throughout $2/5\le r/d\le 5/7$ for $q\ge 2$. Their proofs use earlier estimates, including two intermediate ranges whose original certificate packages are missing. [The evidence map](docs/intervals.md#which-results-join-the-interval) identifies the inputs for each range.

At $d=7$ and $n=19$, the five-sevenths argument predicts 933 squares. The [paper, pp. 18–23](docs/Wanless-Five-Sevenths.pdf#page=18) also proposes an exact loss for requiring connectedness in the scaled family, subject to an explicit lower bound on the scale.

The [interval checks](intervals/README.md) reproduce 58 numerical records, including two exact tests of a limitation at $3/8$. Run `make intervals` with Python 3.11+ and g++ for the full suite, or `make interval-law` for the two tests alone. These computations leave the graph reductions and earlier certificates to be reviewed separately. The Lean theorem above is specific to degree six.

## Scope and attribution

Lunars Research developed the arguments with AI assistance. OpenAI models contributed to mathematical derivation, formalization, adversarial testing and writing. A separate Claude reconstruction contributed to the degree-six investigation. The formal statement, code and verification steps are available here for scrutiny. Internal checks do not establish priority or independent peer review.

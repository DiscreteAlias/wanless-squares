# Interval results and verification limits

[Overview](../README.md) · [Numerical checks](../intervals/README.md) · [One-third paper](Wanless-Third.pdf) · [Formal degree-six theorem](degree-six.md)

**Status on 30 December 2026.** These are computer-assisted arguments for review. The present programs reproduce 58 transcripts. Earlier numerical certificates are missing, and the analytic steps require mathematical review. Only the degree-six theorem has been formalized in Lean.

## What is being maximized?

Let $A$ be an $n$ by $n$ binary matrix with constant row and column sums $d$. Its bipartite graph has $n$ vertices on each shore. With $C_4$ counting unoriented four-cycles, define

$$
\Phi(A)=\operatorname{tr}((AA^\mathsf{T})^2)=4C_4(A)+nd(2d-1),\qquad
\mathcal M(n,d)=\max_A\Phi(A).
$$

Write $n=qd+r$, $q\ge2$, $0<r<d$ and $x=r/d$. The proposed conclusion is that **every** maximizing graph has $q-1$ components isomorphic to $K_{d,d}$ and one connected residual component. The latter is the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per shore. Conversely, every maximizing choice at the smaller order is proposed to work. This would give

$$
\mathcal M(n,d)=qd^4-r^4+\mathcal M(d+r,r).
$$

The equality statement matters. Finding a construction with that score does not rule out other optimizers. At each subsequent step the new remainder must be checked anew.

## Joint repair at seven tenths

The [partial repair estimate](joint-seven-tenths.md) retains a linear saving and a squared-shortage saving together. It uses the dense, crop and deep comparisons from the two historical papers. Run `python3 -I -B checks/joint_seven_tenths.py` for the scalar inequalities.

## A continuous interval from zero through eight elevenths

The [extension across $[2/3,5/7]$](eight-elevenths-range.md) joins the two-thirds proof to [paired transfer](paired-transfer.md). It uses the [joint repair](joint-seven-tenths.md), [14 new comparisons](../intervals/joint-seven/) and specific comparisons from Uniform and Five Sevenths. Run `make joint-seven` for the added work. All numerical inputs for this route are present. With shortfalls one through seven it gives the Euclidean construction and uniqueness up to relabeling for all orders through degree 29.

The [combined proof](connected-thirds.md) covers $q\ge2$, $0\le x\le2/3$. At positive remainder it gives $b=d+r$ and the full equality statement above. At zero all $q$ components are complete. The [dependency table](coupled-cuts.md#8-assembly-and-limits) gives the inputs through $51/100$. The [extension to three fifths](three-fifths.md) uses [growth at quotient two](quotient-growth.md), a [signed deletion bound through one eighth](hole-slope.md#extension-through-one-eighth) and [ten exact comparisons](../intervals/quotient-two/). Use `make quotient-two hole-slope`. The next step uses [growth across the upper half](upper-growth.md) and [eight comparisons](../intervals/five-eighths/) to control movement and concentration across the sign change of $1-x-x^2$. Use `make five-eighths`. The [last step](connected-thirds.md) combines [two estimates for complement repair](repair-thirds.md) with [nine sampling comparisons](../intervals/connected-thirds/) and five bands for the final cut. Run `make connected-thirds`. The union does not require the missing Bridge or Path computations. The historical table below describes the separate route proposed in the earlier drafts.

## All remainders at large order

The [common-neighbor proof](component-deficit.md) bounds the entire part outside complete components at every remainder. It forces at least one complete component when $n\ge9d^5/[80(d-1)^2]$ for $d\ge2$. On its own this does not force $q-1$ complete components. It also gives the exact cost of prescribing the number of components at divisible side. The counting argument is independent of the interval estimates. Its last corollary combines with the paired proof to bound the cost throughout both intervals.

The [two-block proof](uniform-components.md) lowers the general order bound to $.97d^2$. The [component comparisons](remainder-budgets.md) and [new pair bound](component-pairs.md) give at most one noncomplete component below $2d$ and at most one at or above it. Thus an unrestricted counterexample would contain a connected optimizer larger than $30d/11$ by the eight-elevenths range result. The [mixed-pair comparison](mixed-pair.md) restricts a possible second noncomplete component to side below $1.045d$.

The [eventual recurrence](connected-period.md) is also independent of the interval arguments. It describes the best connected score, or the best score at any prescribed number of components, relative to the score one step smaller. It includes an [open question about connected loss](connected-period.md#4-a-sharper-question-for-small-orders).

## Bounds for several deletions

The [score and order comparison](deficiency-growth.md) bounds the trace removed over arbitrarily many deletions and gives a test for concentrated deficiencies. The [seven-below proof](shortfall-seven.md) gives $b=2d-7$ for every $d\ge8$ at remainder $d-7$ and classifies the residual component. The finite proof runs in `make shortfall-seven`, included in `make intervals`. These arguments leave general disconnection open.

The [cut descent](cut-descent.md) gives a conditional route from a cut with at most $d^2/1000$ edges each way to a smaller counterexample on $[1/3,3/5]$. The [proof through three fifths](three-fifths.md) now gives a cut with zero crossing edges throughout that interval directly. A uniform cut bound for unrestricted remainders remains open.

## An interval around one half

The [small-cut proof and certificates](half-cut.md) give $b=d+r$ and the recursive equality statement throughout $[9/20,51/100]$ at every quotient. The [supplier bound](supplier-loss.md) measures the overlap of earlier groups and gives a [separate necessary concentration](concentration.md) on $[1/3,3/5]$ for sufficiently small positive cuts. The proof at one half uses the change of cut and two new exact replays, independent of the missing Bridge and Path certificates. Use `make half-cut supplier-loss`.

## An interval adjacent to one

The [strongest current uniform bound near one](twenty-two.md) is $b=2d-s$ for $d\ge22s$, equivalently $21/22\le r/d<1$. Fractional rectangle selection followed by integral rounding gives the first partition. Counting ordered pairs of opposite crossing edges retains a saving through the final comparison. This argument uses pp. 2–5 and 8–9 of the one-third paper. The two proofs below retain alternative starting arguments.

The [variable-shortfall argument](twenty-eight.md) gives $b=2d-s$ throughout $27/28\le r/d<1$, or $d\ge28s$. It bounds the overlap contribution of exceptional rows, keeps separate track of holes in each group and chooses the replacement sizes on the integer grid. The [rational checks](../checks/twenty_eight.py) cover the scalar inequalities. This proof uses the walk estimate of the one-third manuscript and is independent of historical numerical certificates.

For $99/100\le r/d<1$ the [rectangular partition proof](near-one.md) establishes the proposed disconnection and reduction for all $q\ge2$. Its initial estimate uses the walk count on pp. 8–9 of the one-third paper. The comparison uses the actual mass of holes and the offsets of groups outside two main rectangles. No earlier numerical certificate is needed. This also gives $b=2d-s$ for each integer shortfall $s=d-r$ once $d\ge100s$.

## A family approaching one

The [one-below proof](one-below.md) gives the maximum and all equality cases at $r=d-1$ in every degree. It uses a [stronger removal lemma](quarter-removal.md) and an integer calculation separate from the interval records. This result concerns an integer difference of one. It does not cover all multiples of each of these ordered pairs of parameters. A [separate bound](near-multiples.md) gives $b\le(4s-1)d-s$ when $s=d-r$ is positive and $r>0$.

For $s=2$, the [two-deletion comparison](two-below.md) excludes quotient six. The [shortfall-two theorem](shortfall-two.md) gives $b=2d-2$ and the unique optimizer at every degree $d\ge3$. This uses the near-one argument, two implementations of the finite comparison, and the one-third theorem. It is independent of the missing historical interval certificates.

For $s=3$ the [three-below theorem](shortfall-three.md) gives $b=2d-3$ and classifies all equality cases for $d\ge4$. At $5\le d\le65$ the proof uses 549 pairs of degree and residual quotient. This is an integer shortfall result. Scaling both parameters also scales the shortfall.

At $(d,s)=(9,4)$ the [joint deficiency argument](joint-deficiency.md) gives $b=14$ and every equality case for all quotients. It avoids the missing interval certificates. This calculation does not extend automatically to multiples of degree nine.

The [shortfall-four theorem](shortfall-four.md) extends the conclusion to $b=2d-4$ and classifies all equality cases for $d\ge5$, with no dependence on the missing historical certificates. The outer calculation covers degrees 7 through 87. The complementary calculation uses four additional quotient-two comparisons.

For $s=5$, the [multi-deletion argument](multi-deletion.md) proves $b=2d-5$ with the exact trace and equality for $d\ge6$. It uses the forward degrees of the penultimate block even when deficiencies are present. The finite inputs are degrees 8 through 109 and five complementary comparisons. Combining with $2/5$ from the paired transfer and the preceding shortfalls gives [all orders through degree ten](multi-deletion.md#6-equality-and-scope). This conclusion uses the one-third theorem and avoids the missing interval certificates.

For $s=6$, the [six-below argument](shortfall-six.md) proves $b=2d-6$ and classifies equality for $d\ge7$. The comparison includes fourteen further small degree-remainder pairs. Together the one-third theorem, the first six shortfalls and this small table give every order at degrees 1 through 16. This route does not require the earlier interval certificates. The [detailed check](../checks/six_detail.cpp) recomputes the bounds on every row that survives the preceding estimates.

## Three exact ratios with fresh certificates

At [three eighths](three-eighths.md), a conditional column inequality gives a way around the obstruction on p. 24 of Five Sevenths. A new [sharp terminal comparison](thirds-terminal.md) recovers the [two-thirds](earlier/Wanless-Peeling.pdf) classification. These proofs use the analytic removal and grouping arguments, with all required numerical witnesses [here](../intervals/three-eighths/). The original historical PDFs remain unchanged. The new two-thirds computation covers that exact ratio, leaving the neighboring interval dependencies below in place.

At [eight elevenths](eight-elevenths.md), the exact three-eighths optimum anchors a comparison for the repaired graph. Both [enumerations](../intervals/eight-elevenths/) check the outer and inner bounds needed here. The result uses the analytic filling argument in Sharp and the marked repair method in Five Sevenths, with its own estimates. It adds one exact ratio above $5/7$. The following uniform theorem covers the ratios in between.

## A uniform comparison through three eighths

For $7499/20000\le r/d\le7501/20000$ the [interval proof](around-three-eighths.md) gives disconnection at every quotient $q\ge2$ and identifies equality in terms of **any** maximizing choice for the smaller problem. The [polynomial checks](../intervals/around-three-eighths/) cover the whole interval.

## Two linked intervals

The [paired proof](paired-transfer.md) gives disconnection and recursive equality on both $[3/8,2/5]$ and $[5/7,8/11]$. In the upper interval, $1/x-1$ belongs to the lower interval, so two successive reductions preserve all maximizers. The [14 new comparisons](../intervals/paired-transfer/) and [fixed-side input](thirds-terminal.md) have complete numerical witnesses here. The comparison called `bridge` in this new proof concerns one deletion. It is independent of the missing historical collection B22.

## Papers in reading order

| Review draft | What to look for | Source and verification |
|---|---|---|
| [Seven tenths and three sevenths](Wanless-Seven.pdf) | Equality cases at two exact ratios, the price argument, and the distinction between an optimum on a particular integer grid and a supremum over all scales | [TeX](Wanless-Seven.tex) · [23 transcripts](../intervals/seven/) |
| [From three sevenths to seven tenths](Wanless-Uniform.pdf) | Finite repairs and transfer of all maximizers. The proof of the combined range invokes Bridge and Path. Page 19 gives a separate argument for $2/5$. | [TeX](Wanless-Uniform.tex) · [19 transcripts](../intervals/uniform/) |
| [Five sevenths and two outer intervals](Wanless-Five-Sevenths.pdf) | A marked-edge repair estimate, a connected comparison at large scale, and a limitation of the sampling method at $3/8$ | [TeX](Wanless-Five-Sevenths.tex) · [16 transcripts](../intervals/five-sevenths/) |

The short citations D25 and U26 refer to the first two papers in this table. The earlier Uniform note U15 is a different document.

## Which results join the interval?

Each row identifies the source of a proposed step in the combined interval. Possession of the later integer witnesses does not eliminate the earlier hypotheses.

| Closed range for $x$ | Argument | Computational evidence here |
|---|---|---|
| $[7499/20000,3/8]$ | [Neighborhood of three eighths](around-three-eighths.md) | Both polynomial checks included |
| $[3/8,2/5]$ | [Paired proof](paired-transfer.md) | All required numerical witnesses included |
| $[2/5,3/7]$ | [Five sevenths, pp. 1–17](Wanless-Five-Sevenths.pdf) | Later witnesses and checks included |
| $[3/7,197/400]$ | [Uniform, pp. 1–15 and 18](Wanless-Uniform.pdf) | Later witnesses and checks included |
| $[197/400,67/100]$ | Bridge, B22, Theorem 1 | Original certificate suite unavailable |
| $[67/100,9/13]$ | Path, P23, Theorem 1 | Original certificate suite unavailable |
| $[9/13,7/10]$ | [Uniform, pp. 1–15](Wanless-Uniform.pdf) | Later witnesses and checks included |
| $[7/10,5/7]$ | [Five sevenths, pp. 1–17](Wanless-Five-Sevenths.pdf) | Later witnesses and checks included |
| $[5/7,8/11]$ | [Paired proof](paired-transfer.md) | All required numerical witnesses included |

The intervals meet at their endpoints. The [new interval around one half](half-cut.md) supplies a separate proof on the part $[197/400,51/100]$ of the Bridge row. The historical argument in the table for $[2/5,5/7]$ cannot yet be replayed end to end. The [new assembly through $8/11$](eight-elevenths-range.md) bypasses the missing computations. The remaining interval for uniform coverage is $(8/11,21/22)$, with separate results at particular ratios and orders within it.

## Two ways to test the interpretation

**A concrete example.** At $d=7m$, $r=5m$, the proposed trace is $(2401q+659)m^4$. Thus $q=2$, $m=1$ gives $n=19$, trace $5461$ and $(5461-1729)/4=933$ squares. For the connected variant, [pp. 18–23](Wanless-Five-Sevenths.pdf#page=18) propose an exact loss of

$$
(q-1)(7m-1)^2+23m^2-14m+1
$$

squares when $m\ge\max\{35000\sqrt q,2500q\}$. Page 23 improves the first sufficient scale on p. 18. At $q=2,m=1$, the formula would predict 887 connected squares. Page 22 exhibits a connected graph with 888. The scale condition is essential to the claim as stated.

**A limitation at three eighths.** The [two exact calculations](../intervals/README.md#a-limitation-at-three-eighths) check a distribution satisfying a specific set of relaxed constraints. It violates an identity forced by genuine graph sampling. It therefore challenges the method and gives no counterexample to the graph conjecture.

## Earlier inputs

The following eight historical review copies have the same page numbering as the cited drafts. References in the text to accompanying checks describe the original research. Those packages are unavailable here. The headers identify the archival status. The source for those eight papers was unavailable.

| Reference | Earlier paper | Role |
|---|---|---|
| Sharp (S17) | [A complete component around eight thirds](earlier/Wanless-Sharp.pdf) | Integral enlargement and filling |
| Peeling (P18) | [The two-thirds remainder at every quotient](earlier/Wanless-Peeling.pdf) | Signed removal and terminal comparison |
| Variable (V19) | [Disconnection on a two-sided interval](earlier/Wanless-Variable.pdf) | Single deletions and a correction to P18 |
| Bands (B20) | [Two bands and the ratio three fifths](earlier/Wanless-Bands.pdf) | Grouping and the diagonal error estimate |
| Recursion (R21) | [A disconnection interval and the Fibonacci recursion](earlier/Wanless-Recursion.pdf) | Central interval and finite repair |
| Bridge (B22) | [A full inverse step for the square problem](earlier/Wanless-Bridge.pdf) | Assembly up to 67/100 |
| Path (P23) | [Ordered repairs for the square problem](earlier/Wanless-Path.pdf) | Prefix bounds, deletion and ordered repairs |
| Global (G24) | [Local stability and the Wanless square problem](earlier/Wanless-Global.pdf) | Local comparison and reductions |

The older removal bounds, enlargement, grouping and diagonal arguments are shared dependencies even for later computations. In particular, at five sevenths the connected proof also uses the half-remainder estimates. The early U15 and D16 papers and their witness packages are missing. The later tests of the Path event enumerators and Global estimates cover different questions from their original suites.

**Correction to read with Peeling.** The shifted estimate on Peeling p. 10 requires the allowance $0.000075$ in place of $0.000029$, as explained on Variable p. 27. The scalar margin remains strict, since $0.0013(0.095-0.000075)=0.0001234025>0.0001$. The original Peeling replay is unavailable.

## Further arguments and reproducibility

- The [price lemma](../intervals/seven/dual25/stationarity.md), [batch repair](../intervals/seven/Batch.md), [smaller comparison](../intervals/seven/smaller/Smaller.md) and [alternative second cut](../intervals/uniform/finite26/proof.md) expand individual steps.
- The [rank-eight calculation](../intervals/seven/types25/RankEight.md), [rank-restricted gap](../intervals/seven/rank25/Proof.md), [kernel estimates](../intervals/seven/kernel25/kernel.md) and [local stability criterion](../intervals/seven/stability25/criterion.md) have their own hypotheses. They do not prove the unrestricted interval result.
- Run `make intervals` to reproduce the numerical records, or `make interval-law` for the two tests on the relaxed law. See the [replay guide](../intervals/README.md) for requirements and the scope of each group.
- Run `make interval-pdfs` with pdfLaTeX, Latin Modern, AMS fonts, Booktabs, Microtype, Fancyhdr, Hyperref, Graphicx, Xcolor and Geometry installed. Two passes write copies of the three papers to `build/`. Local PDF bytes can differ across TeX installations.

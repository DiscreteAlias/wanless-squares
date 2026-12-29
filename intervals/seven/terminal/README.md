# The five terminal inequalities at 7/10

These certificates apply to any binary square matrix on equal finite shores of mass N. Each row and column has degree at most one. All products and integrals use vertex masses. Put

    e = N − ∫ A,     K = AAᵀA,     T = ∫ AᵢⱼKᵢⱼ.

**Conclusion.** On each closed region below, T is bounded above by the target less 10⁻⁹.

| Witness | N | Range of e | Additional condition | Target | Floor of certified gap × 10¹² |
|---|---|---|---|---|---|
| high | 2.7 | [.02,.33] | 0 ≤ z ≤ 1/8 and K ≤ 1−z | 2.2566−2.25ze | 117071 |
| low | 2.7 | [0,.02] | K ≤ .976 | 2.2566−.042e | 11971354 |
| res | 1.7 | [.0007,.046] | none | 1.2566−.1e | 45042 |
| sub | 1.7 | [.00055,.0007] | none | 1.2566−.00145e | 15950 |
| tiny | 1.7 | [0,.00055] | none | 1.258 | 1141330 |

The hypotheses are entrywise for K. These statements are only the terminal comparisons. They do not assume a specific preceding deletion procedure or prove that such a procedure preserves the required score.

## Replay

Use Python 3.11 or later with the standard library, from this directory.

    python3 verify.py
    python3 audit.py

Both checkers use the integer arrays in witnesses/ with divisor 10¹². The first builds orbit sums by completing bit masks. The second counts labelled draws grouped by marked-edge hits and independently decodes and tests the witnesses. Both are exact. They use the included event enumerators law.py and draws.py. Output is recorded in verify.txt and audit.txt.

## Why the finite tests prove the claims

Choose A or its transpose uniformly, then draw four rows and five columns independently with replacement, each according to normalized vertex mass. Write D for the sampled bits, p=1/N and b for the target. The random variable F=N⁴D₁₁D₁₂D₂₁D₂₂ has expectation T. Each of the 1,053 array orbits under row and column permutations has uniform conditional probabilities whenever its total probability is positive.

The witness is a sum R of weighted tests in the orders used by law.py.

* 2,576 degree tests multiply an old pattern indicator by one or two independent fresh tests p−Dᵢⱼ, each with nonnegative conditional mean since all degrees are at most one. The independent choices can hit the same vertex.
* 125 transpose differences of exact 4 by 4 pattern indicators have mean zero.
* 536 kernel tests on exact old 3 by 4 patterns use the factor cp²−D₁₅D₄₅D₄₁ for c the indicated upper bound on K. Conditioning on the old lines gives nonnegative mean. The residual cases use zero weights for these.
* 88 fresh-edge identities have the factor p−ep²−D₄₅ on an independent old event or unconditionally. This has mean zero even before averaging the orientations.
* 13 rectangle tests on exact old 2 by 3 patterns J use the factor D₃₄D₃₅D₄₄D₄₅−bp⁴. Each has mean Pr(J)(T−b)p⁴ by independence within each orientation and transpose invariance of T.

The transpose and edge weights can have either sign. The others are nonnegative. If all orbit means of b−F−R are at least g>0, expectation gives

    g ≤ (b−T)(1+p⁴ Σ wⱼ Pr(J)) ≤ (b−T)(1+p⁴ max wⱼ),

where the wⱼ are the 13 rectangle weights. The first inequality forces b>T. The second uses disjointness of the distinct exact old patterns.

The arrays for high contain four consecutive blocks of 2,701 degree and transpose weights, ordered by z and then e at the two endpoints. Then come two 536-vectors indexed by e, two 88-vectors indexed by z and one 13-vector. For low there are two degree and transpose blocks indexed by e, one kernel vector, one rectangle vector and one edge vector. The other three arrays omit the kernel vector. Linearly interpolate each weight in its own variables, bilinearly for the first four high blocks. Because the kernel test depends only on z and the edge test only on e, each orbit slack is separately affine in e and z. The rectangle weights stay fixed. Thus all signs and the least of the corner margins extend to the entire closed region. The two programs each test 12,636 orbit and corner pairs.

# An exact criterion for local linear loss over all blow-ups

Companion to *Wanless-Global*, pp. 5–6 and 9. All arguments below are for finite binary regular bipartite matrices. The converse addresses a local loss proportional to edit distance. A zero first variation alone does not rule out strict local optimality with a smaller order of loss.

## Statement

Let B be a binary matrix of side n with every row and column sum equal to d, where 0 < d < n. Symmetry is optional. Write Φ(B) = tr((BBᵀ)²) = 4C₄(B) + nd(2d−1), where C₄ counts unordered pairs of rows and columns forming an all-ones rectangle. The identity follows by separating repeated indices in the ordered rectangle sum. Collapse equal rows and equal columns, obtaining M with vectors a and b of positive integer multiplicities. Use the original coordinates when forming K = BBᵀB, Q(s) = ‖Bs‖², and Q′(s) = ‖Bᵀs‖². Write vᵢ for row type i and wⱼ for column type j in the original coordinates. In products below vectors on classes are lifted as constant on each class.

The following are equivalent.

* For some c,δ > 0, every t-fold blow-up W of B and every regular competitor A with the same parameters at Hamming distance h ≤ δ(tn)² after optimal independent row and column permutations satisfy C₄(W) − C₄(A) ≥ c t² h.
* All three tests below hold.

1. The reduced matrix M is square and invertible.
2. Solve M diag(b) λ = (Q(vᵢ))ᵢ and Mᵀ diag(a) μ = (Q′(wⱼ))ⱼ. Every binary d-set s has λ·s ≥ Q(s) and μ·s ≥ Q′(s), with equality exactly at the row and column types respectively.
3. For Rᵢⱼ = 2Kᵢⱼ − μᵢ − λⱼ, the minimum occupied value exceeds the maximum empty value. This formula works either on classes or on the original coordinates.

For a symmetric matrix the two prices agree after matching the classes. In the original criterion with repeated columns, prices may be averaged over permutations within each column class, and similarly for rows. This preserves all strict inequalities and a positive gap. The price equations then force the averages above.

## Effective sufficiency

Throughout give each vertex mass 1/t, use these weights in every product and integral, and set Ψ = Φ/t⁴ and m = h/t². In particular C₄(W) − C₄(A) = t⁴(Ψ(W) − Ψ(A))/4. The observations below also audit the proposed proof in the symmetric case.

Put D = min(d,n−d), and let β be the least strictly positive slack in the two binary tests, with β = +∞ if none exists. Take κ = min(1/2, β/(2D)). For s in the fractional d-set polytope, write p for its ℓ₁ distance to the nearest actual row of B. Let X,Y be independent binary d-sets of common mean s, using the same distribution. Such a distribution exists since every nonbinary feasible point has at least two fractional coordinates and can be perturbed both ways. For F(s) = λ·s − Q(s),

    F(s) = E F(X) + ½ E ‖B(X−Y)‖².

If X is an actual row, the corresponding entry of B(X−Y) equals ‖X−Y‖₁/2. This vector has integer entries of sum zero, so its squared norm is at least ‖X−Y‖₁. Conditional expectation given X is then at least ‖X−s‖₁ ≥ p. Using p ≤ 2D gives F(s) ≥ κp. The column version follows by transposition. This proof gives a modulus without compactness or the kernel gap.

Choose the best independent relabeling. Let g be the positive gap in test 3, θ the midpoint, H = max |R−θ| and E = A−W. Expanding the ordered rectangle sum gives

    Ψ(A)−Ψ(W) = 2∫(R−θ)E + 2‖EWᵀ‖²_F + 2‖WᵀE‖²_F + U,
    |U| ≤ 7m².

The four linear terms give 4∫KE, with price and constant terms vanishing by both sets of line sums. Four adjacent quadratic terms give the displayed norms. The other two quadratics, four cubics and the quartic each contain disjoint opposite edited corners, even when labels of a rectangle happen to coincide. Integrating the absolute product at opposite corners with its four independent indices gives m².

Classify a line as heavy when its edit mass z exceeds τ, where 0 < τ < g/(2D). Each shore has heavy mass at most m/τ. Let L be the edit mass between two light lines, and P the integral of p on all heavy lines on both shores. To compute p, aggregate the occupied mass in each original unit group. Its ℓ₁ distance to a binary prototype is exactly the mass of mismatching entries, including for fractional aggregation.

On a heavy row the linear integral plus its row quadratic is exactly −2F(s), by expansion at the original row and the equal row sums. The corresponding statement holds on a heavy column. Summing double counts the linear term at heavy intersections, corrected at a cost at most 2H m²/τ². The light-light linear term is at most −gL.

For a light row let x be its profile difference. Its positive and negative parts have mass z/2 each. The nonnegative columns of B have norm √d, so 2‖Bx‖² ≤ d z² by dropping the cross term between these parts. Since x sums to zero, J−B gives the same norm and improves d to D. Write ℓ for the part of z opposite light columns. Then z² ≤ τℓ + (m/τ)z, since z−ℓ ≤ m/τ. Summing this bound and its transpose gives a total light quadratic cost at most 2Dτ L + 2D m²/τ. Thus with α = min(g−2Dτ, 2κ),

    Ψ(A)−Ψ(W) ≤ −α(L+P) + (7 + 2D/τ + 2H/τ²)m².

Reassign each heavy line to any nearest prototype and keep every light label. The resulting template differs from A by mass at most e = L+P+m²/τ². On each mixed rectangle only the heavy label changed, so its discrepancy is covered by P. The heavy-heavy rectangle is covered in full. If m ≤ τ/2, every new class has mass at least 1/2. For new masses u,v, regularity implies

    ∑ᵢ uᵢ |(Mv)ᵢ−d| ≤ e,      ∑ⱼ vⱼ |(Mᵀu)ⱼ−d| ≤ e.

It follows that ‖u−a‖₁ + ‖v−b‖₁ ≤ C e, where C = 2(‖M⁻¹‖₁ + ‖M⁻ᵀ‖₁) uses induced matrix 1-norms. Restore the class masses by moving exactly half the total deviation, at cost at most n per unit of mass. No rounding occurs because both original and reassigned class masses belong to (1/t)ℤ. A template with restored multiplicities is a permutation of W. Minimality gives m ≤ J₀ e with J₀ = 1 + n C/2.

Consequently a fully explicit bound is

    Ψ(W)−Ψ(A) ≥ (α/J₀)m − V m²,     m ≤ τ/2,
    V = 7 + 2D/τ + (2H+α)/τ².

For example take δ = min(τ/2, α/(2J₀V))/n² and c = α/(8J₀). These constants do not assert a sharp radius. Compared with the original light estimate, τ can be chosen independently of the inverse norm.

## Necessity

All perturbations below have rational data. For each sufficiently small positive rational ε choose an integer t clearing all denominators. Normalized edit mass means ordinary Hamming distance divided by t², and t may vary with ε. A change of O(ε) in class masses on either shore costs at most O(nε) in edit mass by matching like classes first. Thus the resulting competitors lie within any fixed positive radius for sufficiently small ε.

### 1. A singular reduced matrix

Transpose if necessary so that Mᵀ has a nontrivial kernel. Some rational z in that kernel pairs nontrivially with a coordinatewise product of two columns of M. Otherwise the column span would be closed under multiplication and contain the all-ones vector by Mb = d1. Products of columns and complements isolate every row because row types are distinct. This contradicts the nontrivial left kernel. Also ∑zᵢ = 0. Replacing a by a ± εz preserves regularity and totals. As a function of the signed parameter, Ψ is a sum of squares of linear functions with weights bⱼ bₖ and at least one nonzero slope. For each ε one sign gives strict improvement.

### 2. Failure of either binary inequality or an extra equality

Suppose a binary d-set s is not a row and Q(s) ≥ λ·s. Use the original n unit column groups. Form the uniform distribution on the permutations of s within each column class. Write s̄ for its mean, viewed as a vector of per-coordinate averages indexed by classes. Add row mass ε with this distribution, and change the old row masses by εξ where Mᵀξ = −s̄. Column sums stay fixed and ∑ ξᵢ = −1 by multiplying by bᵀ. Every old class stays positive. The new rows are distinct from all old types, since a partial selection within a class cannot be a type, and otherwise the orbit is just s.

For fixed column groups, Ψ is the squared Frobenius norm of the second moment of the row measure (the sum of row outer products weighted by their masses). Therefore

    Ψ(new)−Ψ(old) = 2ε [Q(s) − λ·s] + ε² ‖T‖²_F,
    T = E_orbit XXᵀ + ∑ᵢ ξᵢ vᵢ vᵢᵀ.

Here Q is unchanged by the within-class permutations, and ∑ ξᵢ Q(vᵢ) = −λ·s. In fact T is nonzero. If s selects only part of a class, test T on a difference of two unit vectors of that class. The old rows vanish there and the orbit contributes positively. Otherwise the orbit is a singleton and the old rows are a basis of the class-constant subspace. In this basis the coefficient matrix of each old outer product is diagonal. A rank-one outer product ssᵀ can belong to their span only if s is proportional to one old row, forcing equality by the common weight. This is impossible. Thus the improvement is strict even for a zero slack at an extra d-set. Transpose to treat columns.

### 3. Failure of the kernel gap

Choose an empty class cell (+) and an occupied one (−) with R₊ ≥ R₋. Let Z have entries +1 and −1 there, zero elsewhere, and p = Z1, q = Zᵀ1. Define

    Mη = −diag(a)⁻¹p,     Mᵀξ = −diag(b)⁻¹q,
    u = a+εξ,             v = b+εη.

The perturbations sum to zero by Mᵀa = Mb = d1 and ∑p = ∑q = 0. Use the template M with new masses u,v, provisionally denoted W′. Relative to W′ the desired signed edge mass table is εZ + ε²Y. For exact degrees the row sums of Y must be −diag(ξ)Mη and the column sums −diag(η)Mᵀξ. These have equal total −ξᵀMη. A rational table with these margins exists by filling a last row and column. Add a sufficiently large positive multiple of

    diag(a) [(d/n)11ᵀ−M] diag(b).

This has zero margins and is strictly positive at every empty cell and strictly negative at every occupied cell. Thus Y has the required signs. For small ε every cell can realize its signed mass by adding edges in an empty block or deleting in an occupied block, uniformly in degrees on both sides. Explicitly, for each rational density r = m₀/k₀ of edits, split both shores of that cell into k₀ equal groups and edit m₀ cyclic diagonals of groups. A sufficiently divisible t works simultaneously for every cell. All lines have total edit mass O(ε) relative to W′, and the total edit mass is 2ε+O(ε²).

Changing template masses contributes the first variation

    2ε [∑ᵢ ξᵢ Q(vᵢ) + ∑ⱼ ηⱼ Q′(wⱼ)]
      = −2ε [λ·q + μ·p]

where the prices on the right are class values. Editing the template contributes 4ε⟨K,Z⟩ + O(ε²), since the cubic kernel changes by O(ε) and every line is edited by O(ε). Products with two edited corners integrate to O(ε²), whether adjacent or opposite. Hence

    Ψ(A)−Ψ(W) = 2ε(R₊−R₋)+O(ε²).

For a strict reverse gap this already gives strict improvement. For equality it remains to check distance **after arbitrary relabeling**. Let E = A−W′. Its weighted operator norm is O(ε) by the maximum absolute row and column sums, while ‖E‖²_F = 2ε+O(ε²). For every relabeled W₀, the difference W₀−W′ has rank at most twice the order k of M. Projecting away its column space removes at most 2k‖E‖²_op from the squared Frobenius norm of E. Thus

    ‖A−W₀‖²_F ≥ 2ε−O(ε²).

Both A and W₀ are binary, so this is their normalized edit distance. The linear loss bound is impossible at equality, completing the converse.

## The circular family

For n ≥ 2d and d ≥ 2, write Cᵢⱼ = 1 if i+j mod n is less than d, and zero otherwise. This is the interval matrix after a reflection of columns with an appropriate offset. Consecutive intervals overlap, so the bipartite graph is connected. By subtracting two successive equations of Cz = 0, one gets zᵢ = zᵢ₊d. The matrix is invertible exactly when gcd(n,d) = 1. Indeed if the gcd exceeds one, any nonzero periodic vector of that period summing to zero over a period is in the kernel. The circular matrix has no duplicate rows or columns, so the necessity argument applies. In particular, the coprimality restriction cannot be dropped.

### Exact binary slack

An interval gives Q = q₀ = (2d³+d)/3. For any binary d-set the entries of Cs have sum d² and adjacent cyclic differences of magnitude at most one. Denote the minimum by a and maximum by h = d−b, and put c = a+b. Every integer strictly between a and h occurs at least twice along the two arcs from a minimum to a maximum. Summing the identity z² = (a+h)z − ah − (h−z)(z−a) and using those two copies gives

    q₀−Q(s) ≥ (n−2d)a(d−b) + d(a²+b²) − (c³−c)/3.

If h = d the set is an interval. Otherwise b ≥ 1. For c ≥ 2 the lower bound is at least dc²/2−(c³−c)/3, increasing on [2,d] from 2d−2. For c = 1 the extremes are 0,d−1. Reserve two copies of each integer from 1 to d−2. The remaining sum is 3(d−1)+1. Maximizing squares at fixed sum with values between 0 and d−1 fills as many entries to the upper bound as possible and leaves at most one intermediate entry, by transferring one unit from the smaller to the larger of two intermediate values. This contributes at least d−2 additional units to the penalty ∑(h−z)z beyond the reserved copies, also valid for d = 2. The displayed lower bound therefore improves from d to 2d−2 in this case as well.

The set {0,…,d−2,d} attains 2d−2. Moving the last selected column one step away from a length-d interval lowers its overlap with each of the other d−1 columns by one, counted twice in Q. The binary slack is exactly β = 2d−2 for the price λ = q₀/d. Hence κ = 1/2.

### Kernel and global comparison

On row zero the occupied kernel is the sum of d−|j−k| over k = 0,…,d−1, smallest at an endpoint with value d(d+1)/2. On an empty position j its value is T((2d−1−j)₊) + T((j+d−n)₊), where T(u) = u(u+1)/2. The two arguments sum to at most d−1, so the maximum equals T(d−1), attained at j = d. Translation treats every row. Consequently the adjusted gap is precisely 2d.

Write n/d = q+x with q ≥ 2 and 0 ≤ x < 1. The Euclidean trace satisfies F(n,d)/d⁴ ≥ q+x⁴. For d ≥ 3 we have q₀/d³ ≤ 19/27. The tangent to x⁴ at 4/7 has slope 256/343 > 19/27. Thus

    [F(n,d)−nq₀]/d⁴ ≥ 16/27 − 768/2401 > 1/4.

For d = 2 and n odd, the exact formula is F(n,2) = 16q+2 and nq₀ = 6(2q+1). The normalized trace difference is q/4−1/4, equal to 1/4 precisely for n = 5. Therefore the **sharp uniform lower bound on the square loss in this coprime family is (td)⁴/16**, attained at (5,2). The original strict lower bound (td)⁴/64 holds with room to spare.

## Examples testing the converse

Let d be 4 or 5. Take the direct sum M of the circular matrix of side 2d+1 and the degree-d matrix J−I of side d+1. Both summands are invertible. The prices are constant in each component, equal to (2d²+1)/3 and d²−d+1 respectively. In the second component all d-sets are rows. Selecting positions from both components with counts k,d−k gives Q ≤ d[k²+(d−k)²] ≤ 40 for d = 4 and ≤ 85 for d = 5, strictly less than the corresponding minimum prices 46 and 89. Hence both binary tests pass strictly off the prototypes. But the minimum occupied circular value of R is −(d−1)(d−2)/3, the maximum empty value in the second block is −2, and all other values respect these extrema. The gap is zero for d = 4 and −2 for d = 5.

In these examples even strict local maximality fails. Use zero-based indices. Let Z be diagonal with −1 at 0, +1 at 2d+1 and zeros elsewhere. Put ξ = −M⁻¹Z1. Use masses u = 1+εξ on both shores, with ∑ξ = 0. Delete regular degree ε within the first marked diagonal block and add regular degree ε in the second. These operations restore all degrees because Mu+εZ1 = d1. Choose t to clear denominators. Within a block the edits may be made symmetric using tε consecutive cyclic antidiagonals.

The new symmetric operator on the subspace constant on each class has matrix M+εH, where H = M diag(ξ)+Z. Its contribution to the fourth trace exceeds the original trace by exactly

    d = 4     18ε² − 4ε³ − 7ε⁴/16
    d = 5     4ε + 118ε²/5 − 156ε³/25 − 67ε⁴/125.

For verification, the four coefficients in increasing order are 4 tr(M³H), 4 tr(M²H²)+2 tr(MHMH), 4 tr(MH³), tr(H⁴). The orthogonal complement adds a nonnegative trace. Both polynomials are positive for sufficiently small positive ε. This supplies exact improvements including in the zero-gap example, without asserting that every zero-gap example admits an improvement.

## Reproducible diagnostics

Run `python check.py` using standard Python 3.10 or newer with assertions enabled. The saved transcript is `check.txt`. The tests compare exact integer and rational values. They exhaust 139,690 circular binary sets on sides through 17 and 1,504 class-count vectors for the Euclidean (27,10) matrix. The latter count vectors suffice since identical columns make both Q and λ·s depend only on the selected counts. Two direct sums test all 1,001 and 6,188 d-sets, the four trace coefficients and six concrete finite improvements.

At (27,10), taking τ = (g−1)/(2D) gives the following valid constants.

| Base | β | g | H | τ | δ | c |
|---|---:|---:|---:|---:|---:|---:|
| Euclidean | 10 | 2 | 606/5 | 1/20 | 5/73837940148 | 5/4144 |
| Circular | 18 | 20 | 96 | 19/20 | 1805/389098372896 | 5/24448 |

These radii are deliberately conservative. The Euclidean constants use the original row and column price tests, verified at this particular side by the class-count enumeration. This audit does not independently reprove the recursive derivation of Euclidean prices in all dimensions on pp. 7–8. It does verify the general criterion, the rounding step, the circular claims, and sharpens both the circular bound and the scope of the criterion. No claim about a global interval follows.

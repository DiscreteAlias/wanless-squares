# Verification and reproduction

[Overview](../README.md) · [Manuscript](Wanless-Third.pdf) · [Source](Wanless-Third.tex) · [Manifest](../SHA256SUMS)

The [degree-six guide](../degree-six/README.md) covers the machine-checked result for all orders at degree six. Use `make six` for the full Lean audit. The [interval guide](intervals.md) identifies the later papers and their dependencies. For the corresponding [58 numerical records](../intervals/README.md), run `make intervals` with Python 3.11+ and g++ supporting C++17 and 128-bit integers. Use `make interval-law` for just the two tests at $3/8$. Run `make three-eighths` for the independent obstruction reconstruction, the new certificates and the two-thirds rank checks. Run `make eight-elevenths` for the additional seven certificates and scalar inequalities used at the next ratio. Run `make around-three-eighths` for the uniform comparison, two implementations of the polynomial checks and direct construction tests. Use `make paired-transfer` for both polynomial expansions of the [14 continuous comparisons](../intervals/paired-transfer/) and the exact constants in the [uniform proof](paired-transfer.md). Its fixed-side input is included in `make three-eighths`. All these checks also run under `make intervals`. The [common-neighbor theorem](component-deficit.md) has a separate standard-library command, `make component-deficit`. This enumerates small binary matrices and checks the construction, equality test and scalar constants. It also runs under `make replay` alongside the four historical transcripts and the independent model audit.

Run `make uniform-components` for the [quadratic bound](uniform-components.md). This checks the two-block edits, neighborhood counts and scalar constants. It is part of `make replay`.

Use `make mixed-pair` to check [the mixed-pair proof](mixed-pair.md). It runs in `make intervals`. Expect 7,462 nonedge trims, a final gap of $57123/800000000$ and three matching checks of 322,560 positive coefficients. These are additional to the eight cases for the five-eighths result.

Use `make component-pairs` for the [two-component theorem](component-pairs.md). It checks scalar bounds for the two deletion prices and a rational covering of the triangle by 293 accepted rectangles, skipping seven outside the domain. A [second internal review](five-eighths-review.md) gives an independent verification in 25 triangular regions. It runs in `make replay`. The theorem also relies on the five-eighths argument whose comparisons run in `make intervals`.

Run `make remainder-budgets` for the [component comparisons](remainder-budgets.md). This is also part of `make replay`.

Run `make variable-shortfall` to reproduce two arguments. For the [21/22 theorem](twenty-two.md), the checks cover the fractional selection constants, ten successive improvements, the strict final comparison and 8,674 grid examples. The [direct counts](../checks/rectangle_controls.py) test 292 crossing patterns and 375 local configurations, including 27 with a strict correction when both offsets are negative.

The target also checks the [27/28 proof](twenty-eight.md). It checks two partition polynomials, the local constants, eight successive bounds and the final strict comparison with rational arithmetic. It also checks the choice of new group sizes on 8,674 small instances. The walk estimates and the general partition and repair arguments require mathematical review. The target runs in `make replay`.

Run `make outer` for the [near-one proof](near-one.md). Expect the constants to pass, 4,608 regularizations with 1,536 indirect moves, and 84 walk profiles. Four profiles at degree 300 test the interval and the trace of the two-group competitor. The others test counting formulas on small examples outside the interval. They cannot verify the argument for all matrices. The proof uses analytic inequalities on the full range.

Run `make shortfall-three` with a C++17 compiler and `cmp` for the [three-below argument](shortfall-three.md). The target runs in `make replay`. It checks the smaller proof for inner degrees 6, 7 and 8, verifies 300 recurrence inputs, constructs 126 candidates and tests all representatives in three small censuses. The two C++ calculations must agree byte for byte on 551 rows. The first 549 give degree, residual quotient, total calls to the moving-group test, calls after splitting by hole count, calls to the original-square bound and its largest excess, or `excluded` if no value was retained. Expect the largest retained excess $-50$ at $(8,2)$ and the last two inner values $-26,-66$. The independent replay scans 670,701,504 integer hole differences across both prices. See `build/three-scores.txt` and `build/three-replay.txt`. The `--boundary` test requires a surviving value $+93$ at shortfall four. The programs check the finite inequalities and share the mathematical reductions. The general graph argument remains subject to review.

Run `make shortfall-seven` with Python 3.11+, C++20 and `cmp` available for the [seven-below proof](shortfall-seven.md). The intervals job runs this together with `make interval-checks` under `make intervals`. Four processes divide the input degrees modulo four. The [schedule check](../checks/seven_schedule.py) compares all 293 summaries to [the reference](../checks/seven-below.txt). The first twelve fields are as at shortfall six. The last two count the rows with a repeated first-step support evaluation and the rows with a repeated penultimate step. Five rows at degree 17 keep the earlier prior.

The full list is generated at `build/seven-below-detail.txt` and checked by SHA-256. Each row contains $d,s,Q_{\min},c,e,h,f,x,A,B$, the old prior and excess, the required score, the revised prior and the excess after revision. Run `make seven-details` to assemble the four existing sets of files and repeat both final calculations and the matrix controls. The C++ and Python results must each be strict for all 7,538 rows. The Python program repeats the original final calculation with all prices before the new tests. The detailed programs share the input list and prior estimates. Their agreement checks the last inequalities. Expect 245,821 small matrices, 13,104 failures when the correction is omitted and 19,440 tight positive bounds on the lost mixed pairs.

The optional `make shortfall-seven-audit` uses four processes and C++17. It can take substantially longer than `make shortfall-seven` and runs separately from CI. Its [generator](../checks/six_enumeration.cpp) reads no tables. The [comparison](../checks/check_seven_enumeration.py) matches fields 1 to 3 and 5 to 7 of all 293 summary rows, retaining the duplicate. It checks the SHA-256 of all 7,538 distinct twelve-field rows sorted as ASCII lines with single spaces and final newlines. This digest is `64c4e29e2afba92d14ee6e9dea3eb7126ad5df02a8136afe6c8c51b7313121b3`. If `build/seven-below-detail.txt` is present, it also compares the twelve fields directly. To repeat the comparison on saved outputs use `python3 -I -B checks/check_seven_enumeration.py --assemble`.

Run `make half-cut` for the [interval around one half](half-cut.md). This uses only the Python standard library. Expect 2,700 nonnegative scalar coefficients, 131 of them zero, then 268,800 strictly positive coefficients on 64 segments. The second program for the interval must reproduce all five scaled minimum values in the proof by interpolation. Both programs read the same [integer witnesses](../intervals/half-cut/). This target runs as part of `make intervals`. The accompanying small-cut checks run under `make supplier-loss`. The grouping, order comparison, repair, removal and graph interpretation require mathematical review.

Use `make packing` with the replay dependencies to verify the [Hall obstruction](quotient-growth.md#6-a-heaviest-square-whose-exterior-cannot-take-a-perfect-matching) and 2,272 one-line growth trials. The constructive test checks every assignment with integer arithmetic. It runs under `make replay`.

Run `make connected-thirds` for the [proof through two thirds](connected-thirds.md). It runs both targets below and the [cut arithmetic](../intervals/connected-thirds/cut.py). The latter checks the deficit tangent, repair blend, both movement endpoints in each band, 50 stationary endpoints and eight example constructions. Expect minimum stationary margins times $10^6$ rounded down of 15,875, 8,082, 2,486, 9,131 and 2,112. Each of the five bands includes both endpoints.

Run `make thirds-repair` for the [two complement repair estimates](repair-thirds.md). Expect 6,482,341 matrices, 2,888,672 switches, and 29,439 local states for the interpolated calculation. This runs under `make intervals`.

Run `make thirds-comparisons` for the [two-thirds sampling comparisons](../intervals/connected-thirds/). Three exact checks cover 579,840 positive coefficients on 144 segments, followed by 24 damaged-input rejections. This target runs under `make intervals`.

Run `make five-eighths` for the [proof through five eighths](five-eighths.md). It includes `make eighth-comparisons`, three exact verifications of 618,240 coefficients on 171 segments and eighteen damaged-input rejections. The [layout and minima](../intervals/five-eighths/) specify the witnesses. The target also runs `make upper-growth` for the [general growth argument](upper-growth.md) and checks the cut estimates with rational arithmetic. The signed changes are separately tested by `make coupled-controls`. All run under `make intervals`.

Run `make review-three-fifths` for the [independent internal replay](three-fifths-review.md) of both deletion prices and all ten comparisons. It uses the Python standard library and runs in `make intervals`.

Use `make quotient-two` for the [extension to three fifths](three-fifths.md). Two programs check the same 1,706,880 strict coefficients on 506 segments. See the [ten minima and all parameters](../intervals/quotient-two/). The local checks include 115,184 subregular complement expansions, a repair that needs two deletions for the chosen demands and 11,970 pairs of sorted shores. Both checkers must reject six deliberately damaged witnesses, for 12 rejections. The controls use temporary copies. This target uses the standard library and runs under `make intervals`. Its analytic inputs include [growth at quotient two](quotient-growth.md), grouping and the signed deletion bound below.

Run `make coupled` for the [deletion comparisons](coupled-cuts.md). Two implementations verify 1,102,080 strict Bernstein coefficients for the cut with a charge for moving lines, followed by 3,187,200 for the growth comparison at smaller degree. Each checks 4,289,280 coefficients in total. Their nine minimum values are in the proof. The [cut constants](../intervals/coupled/charges.py) include 11,970 pairs of sorted shores. This runs under `make intervals`. The correspondence to the graph problem, the order growth proof and the analytic inputs in the [dependency table](coupled-cuts.md#8-assembly-and-limits) are separate mathematical obligations.

Use `make coupled-controls` to test the [signed tangent identity](../checks/cut_audit/changes.cpp) on all 262,144 ordered pairs of binary matrices of side three. Expect 223,290 changes of both signs and 1,127 outside extensions. The [negative controls](../intervals/coupled/negative.py) operate on temporary copies of the two certificates that use the second moment. Remove the first knot, reverse a degree multiplier, omit the moment weight or double it at all knots. Both checkers must reject each change in each case, giving 16 rejections. These controls are included in `make intervals`.

Run `make hole-slope` with SymPy for the [sharper signed removal bound](hole-slope.md). Expect 118 accepted patches for the rate $1.70$ through $.108$ and 101 for $1.75$ through $1/8$. The separate fixed-degree interpolation in `make cut-audit` checks both rates. The integrated crossing estimate and use of the support sizes require mathematical review. This target runs under `make replay`.

Use `make cut-audit` with the replay dependencies, including SymPy, for [additional independent checks](../checks/cut_audit/). Three internal reviews of [PR 27](https://github.com/DiscreteAlias/wanless-squares/pull/27) found no blocking error. They clarified the domain of the crossing estimate before the final deletion and the allowed range of changes in cut size. The analytic arguments still need external review. Earlier results used by the order comparison were checked for applicability.

* [Interior parameters](../checks/cut_audit/interiors.py). A third method uses bitsets of labeled words and directly interpolates the weights. Expect 17 interior choices with 192 positive orbit means each. Without the extra moment test the same weights must fail at each of the four choices using it. This tests the role of the moment in these particular certificates.
* [Independent slope replay](../checks/cut_audit/slope_alt.py). Recover fixed degrees $(3,3,5)$ by rational interpolation and check all four ratio corners. Expect 25, 31, 31 and 86 accepted patches. The first proof uses symmetry and different polynomial degrees, hence different counts.
* [Exhaustive supplier and repair check](../checks/cut_audit/exhaust.cpp). For sides 3 through 7, sort rows, fix the first-side columns by relabeling and check all row cuts with $0\le v\le1$. Expect 35,914 row multisets and 2,819,343 cuts, including 192 positive-mass equalities and 1,051,808 cuts using repair switches. Check 132,709,818 binary assignments of group labels at positive cuts, up to simultaneous label exchange. The [diagonal stress test](../checks/cut_audit/diagonal.cpp) uses exact arithmetic on seeded examples of deficient matrices at degrees 66 through 119 with two to four groups. Its profiles can vary with the C++ library.
* [Size changes](../checks/cut_audit/cut_descent_audit.py). Enumerate by residual column capacities and compute trace using four-cycle counts. Expect the same 98,732 ordered pairs with minimum slacks 9, 10, 15 and 20 by side, 175,660 swap tests and 263,188 paired moves.
* [Sampling check](../checks/cut_audit/orthogonal.py). Generate orbits by adjacent swaps and transposition, form events by truth tables and convert ordinary powers to the Bernstein basis. All 268,800 coefficients must pass with the same five scaled floors. [Scalar check](../checks/cut_audit/scalar.py). Rebuild the local removal polynomial from the diagonal and crossing terms. Expect 131 zeros and least positive coefficient $1/96$ among 2,700.

Run `make supplier-loss` for the [loss from distinct suppliers](supplier-loss.md). The calculation covers 4,900 cuts and 176,400 group assignments. At side 37 it also requires the false bound of 5,784 from ignoring overlap against the actual 6,360 and the valid bound of 6,936. The same target checks the [concentration and small-cut constants](concentration.md), including both endpoint margins above .06. The [descent check](../checks/cut_descent.py) verifies both fixed-size gaps, the change-of-size cost $31/1125$, the adjacent mixed terms for 98,732 ordered pairs, and the example in the [descent proof](cut-descent.md). This is part of `make replay`.

Run `make indirect-repair` for the [joint shortage estimate](indirect-repair.md). This C++17 control tests the scalar minimum through degree 256 and all eligible first steps on 31,512,225 labelled matrices across four choices of degree and side. Expect 357,965,839 insertions, 109,156 switches and 11,412 instances attaining the step bound. The target runs under `make replay`.

Run `make deficiency-growth` to check [the deletion and trimming estimates](deficiency-growth.md). The controls test both signs of the change in deficiency, all square matrices of side four with degree cap two or three and all eligible sets of lines to trim. Expect 19,441 signed transitions, 1,045,884 trims and 90,736 strict cost improvements. The 2,500 single increments and 40,425 combined comparisons use construction values through degree 100. The uniform conclusions use the analytic proof. This target also runs in `make replay`.

Run `make five-six-review` for [independent checks of shortfalls five and six](five-six-audit.md). This runs in `make replay`. Expect 1,738 and 2,735 distinct inputs respectively, five above-quarter hole counts ruled out by repair, 828,715 intermediate matrices including repeats, 40,319 terminal matrices and 12 tight exterior caps. A separate calculation checks 213 supplied rows and an alternative bound for each. The tests use Python 3.11+ and C++17.

Run `make shortfall-six` with Python 3.11+, a C++17 compiler and `cmp` for the [six-below result and degrees through sixteen](shortfall-six.md). This target, `make shortfall-five` and `make shortfall-six-audit` run in parallel under `make replay`. The separate `make six` command checks the Lean theorem at degree six.

Expect 273 rows covering 2,735 distinct triples and 544 small-degree plus 147 six-below construction checks. Compare `build/below-six.txt` with [the expected summary](../checks/six-below.txt). The first ten fields are as in the five-below comparison below, with the group field giving its first quotient. The last four give its last quotient, counts of terminal states above the quarter limit, regular two-deletion comparisons retained for the extra estimates and retained comparisons at larger quotients. There are three terminal states above the limit. They use the alternative test of [Section 3](shortfall-six.md#3-finite-proof-of-disconnection).

Compare `build/below-six-detail.txt` with [the 213 retained rows](../checks/six-below-detail.txt). The columns give $d,s$, the initial quotient of the group, $c,e,h,f,x$, maximum row and column hole counts, previous upper score for earlier deletions, excess before the new tests and revised upper score for earlier deletions. The detail program recomputes the two prior scores, the original terminal excess and the revised comparison for each row. Expect 13 regular and 200 multi-step boxes with maximum final excess $-29$. This second calculation checks the final comparisons. The additional cross-check below verifies generation of the list.

Run `make shortfall-six-audit` to regenerate both the group counts and the difficult cases from the parameters alone. The C++ program writes `build/six-groups-replay.txt` and `build/six-candidates.txt`. It does not read the expected tables. A separate Python program compares the first three and fifth through seventh fields of each summary row and the first twelve fields of each detailed row. Sorting preserves multiplicities. Expect 273 matching groups and 213 matching retained comparisons. The two enumeration paths use different arithmetic implementations. Both rely on the analytic reductions in the proofs.

Run `make shortfall-five` with Python 3.11+, C++17 and `cmp` for the [multi-deletion criterion and shortfall-five theorem](multi-deletion.md). The target is included in `make replay`. The Python controls check 262,144 assignments, 34,028 sorted equal-sum margin pairs, 9,933 feasible pairs, 27,520 direct insertions, 720 switches and 117 constructions. Dropping the block restrictions permits 19,961 margin pairs. A degree-13 control removes the penultimate support bound and must leave just two terminal comparisons, at $+33$ and $+76$.

Compare `build/five-scores.txt` with [the 209 expected rows](../checks/five-scores.txt). Columns give degree, shortfall, group (2 alone or 3 through 18), moving tests, rows after the coarse test, strict repairs, detailed profiles, ranges of maximum degrees tested, singleton ranges and the largest excess at the stopping tests. A dash means no such excess was recorded. The first five rows are inner cases. The sums count one repeated quotient-two input at degree 10. The first successful price can end a test, so the last column has no interpretation as a sharp gap.

The two calculations compare `build/five-profiles.txt` with `build/five-replay.txt` byte for byte. Expect 12,331 rows giving $d,m$, group, $c,f,e$, common-slope score, coarse terminal bound and revised score. Of these, 2,026 are removed by strict repair after the other initial tests and 4,958 reach the detailed terminal bound. The second program checks the moving inequalities via the half-plane calculation in `four_audit/moved.hpp`. Both share the mathematical reductions. For the all-orders corollary through degree ten the separate `make paired-transfer` target checks the interval containing $2/5$.

Run `make four-audit` for the [additional adversarial checks](four-audit.md). It runs both shortfall-four programs, the smaller direct comparisons, the unsaturated example, a census of 4,345,126 pairs of heaviest deletions and a third calculation of the 1,105 detailed rows. It compares `build/audit-tail.txt` with `build/four-profiles.txt`. Expect 256,701 batches, 2,424,764 individual moving checks and 157,507 inputs to the terminal calculation. It runs in `make replay`.

Run `make shortfall-four` for the [four-below theorem](shortfall-four.md). The target is part of `make replay`. Both C++17 implementations must agree byte for byte on the 166 rows in `build/four-scores.txt` and the 1,105 detailed rows in `build/four-profiles.txt`. They make 646,955 moving-group calls. The separate control drops the support constraint and must recover all 20 nonnegative comparisons. The graph controls check 74,088 block pairs, including 66,084 strict improvements and 40,218 tight improvements. They also construct 168 candidates and check both shores, the count and the complete components.

After compilation, `build/shortfall-four --controls` checks the explicit degree-nine example by all 817,190 column sets at the first deletion and all 2,002 at the second. Expect trace gap $-3764$. It also enumerates the 6,474,726 binary matrices of side five with degrees at most three. There are 245,821 with a heaviest leading three-square containing at least one hole, in 111 profiles. Of these, 4,896 have $h=e$. The direct trace comparisons include the case with no possible active crossings.

The summary columns give $d,s$, the first quotient of the group (2 alone or 3 through 14), moving-group calls, detailed profiles, profiles requiring the first-step comparison and largest final excess or `excluded`. The last four rows concern the complementary problems. The detailed columns give $d,s$, the group, $c,S_e,e,h,f$, the coarse bound, the priced terminal bound, the excess before coupling, the revised prior score and the final excess. The largest final excesses are $-9$ outside and $-24$ inside. The analytic reductions are shared and remain subject to review. The shared C++ code in `shortfall_common.hpp` and `shortfall_replay_common.hpp` continues to run on the earlier 551-row comparison.

Run `make joint-deficiency` for the [two-deletion inequalities and degree-nine application](joint-deficiency.md). This standard-library replay keeps the original $+93$ control intact. Expect old excesses $16,32,93,16,32,19,9$, then $-176,-85,-50$ for the joint first bound at quotient two and $-154,-138,-77,-154,-138,-151,-161$ using terminal concentration alone. It checks both restrictions separately and together, tests all 3,136 sorted pairs of margins against all binary $3\times5$ matrices (152 feasible pairs), checks the two-shore inequality on all $2\times2$ hole patterns and counts squares in eight candidates. This target runs in `make replay`. The analytic argument remains subject to review.

Run `make shortfall-two` with C++17 and `cmp` for the [full shortfall-two proof](shortfall-two.md). This target is part of `make replay`. It checks 172 constructions and 1,390 representatives at four small orders, then compiles two calculations and compares their 784 rows byte for byte. Both must pass 18,448,685 terminal comparisons. The largest retained excess is $-24$ at $(d,Q)=(5,2)$. Nine pairs finish before the final estimate. The output files are `build/shortfall-scores.txt` and `build/shortfall-replay.txt`. The code checks the finite inequalities, leaving the graph reductions and all-degree input theorems for mathematical review.

Run `make two-below` for the [two-below reduction](two-below.md). Expect the rational comparisons to pass and the graph checks to report 38 direct and 152 indirect one-hole repairs. The continuous proof applies at all degrees.

Run `make one-below` for the [one-below family](one-below.md). Its integer comparison for degrees 4 through 99 is a premise of the proof. Separate finite tests check the scalar formula on a grid and count squares directly in the construction. Arithmetic controls also cover the complementary equality calculation and the crossing and endpoint comparisons for the [fixed-shortfall bound](near-multiples.md). This target also runs in `make replay`.

The [eventual recurrence](connected-period.md) is tested by `make connected-period` on small matrices and larger explicit constructions. It also runs in `make replay`. In addition to the results proved in the note, the program tests an explicitly conjectural connected lower bound only on the indicated finite inputs.

A separate [connected search](../checks/connected_small.cpp) runs under `make connected-small` or `make intervals` with g++ supporting C++17. It checks the connected maxima at degrees three and four through side eleven in the domain $n\ge2d$.

The remainder of this page concerns the one-third manuscript.

The manuscript contains the general mathematical argument. This guide identifies the calculations a reader can reproduce and the steps that still need mathematical review.

## Run from the repository root

The first command needs only Python 3.11 or later. Use a normal interpreter with assertions enabled.

```sh
python3 -B verify.py
```

The complete replay was tested on Linux with CPython 3.12.16. It needs the packages in [requirements.txt](../requirements.txt). With those packages installed all four scripts run offline.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py --full
```

The corresponding Make targets are `make check`, `make replay PYTHON=.venv/bin/python` and `make coverage`. The replay target also runs the independent equality audit and the component checks described above. The [GitHub Actions workflow](../.github/workflows/verify.yml) has separate jobs for the one-third replay, degree-six formalization and interval records. It runs on pull requests to `main`, pushes to `main` and manual dispatch.

The runner checks file coverage and SHA-256 digests before and after a replay, and compares the regenerated text to the saved transcripts. In a Git checkout, coverage uses the paths in the Git index and reads their working-tree bytes. In an unpacked source archive, it checks the regular files outside `.git/`, `.venv/`, `build/` and Python caches, additionally skipping `degree-six/.lake/` and ignoring `.DS_Store`. The manifest omits itself. A changed file or transcript stops the run. Matching checksums establish agreement with the supplied manifest.

## What each run covers

| Script and output | Scope |
|---|---|
| [exact.py](../checks/exact.py) · [transcript](../logs/exact.txt) | Compares the six rows of the source table to the checker, tests six polynomial minima for (8) and verifies both endpoints of all 29 intervals for (10) with rational arithmetic. Also checks constants for the partition, repair, merging and resizing. |
| [seven.py](../checks/seven.py) · [transcript](../logs/seven.txt) | Exhaustive count for $n=7$, $d=3$. Uses row intersections to count squares directly. No other result or input file is needed. |
| [algebra.py](../checks/algebra.py) · [transcript](../logs/algebra.txt) | SymPy identities for the walk expansion, the charge for earlier edges, three local cases, the resizing threshold, clone enlargement, centered products and flow endpoints. |
| [direct.py](../checks/direct.py) · [transcript](../logs/direct.txt) | Seeded finite examples with integer matrices. Includes 600 rectangle checks, 360 crossing counts, 978 cases of (4), 1,086 cases of (16), 4,493 networks and five families of clone comparisons. Also counts 3,834 squares in the example with $n=30$, $d=9$. |

The minimum endpoint gap in (10) is $13/9600$ on the first table row, in the interval $[17/100,29/100]$. Extending the endpoint checks to the interiors uses concavity. The six tests for (8) include a vertex evaluation when the quadratic has an interior minimum.

## How the census accounts for labels

Fix the first row to have its ones in columns one through three. There are $\binom{7}{3}$ choices before fixing it, all equivalent by permuting columns. Keep the columns labelled throughout the search. Sort only the other six rows by their bit masks. A column with zero residual degree cannot be used again. A column with as many unfilled positions as rows left is compulsory in each of those rows.

A completed multiset with multiplicities $m_j$ among the last six rows has weight $\binom{7}{3}6!/\prod_j m_j!$. The first row remains distinguished even if its mask appears again. Each pair of rows with $c$ common columns contributes $\binom{c}{2}$ squares. Three identical rows saturate their three columns, giving a complete component. The code tests that property after counting the squares.

## Points for independent review

- **Pages 2–7.** Check the common threshold under fractional row and column moves. The external degrees in (2) include edges to groups already removed. The adjacent rectangles omit them. The coefficient calculation in (5) reconciles these two counts.
- **Pages 8–11.** Check the multiplicities of walks with two, three and four crossing steps, the simultaneous move along a simple directed cycle, and the changes to the fourth moment during repair and trimming.
- **Pages 12–15.** Check the cut bound (14) for all subsets, the expected weights under each sampling rule, and the centered products in (15). The finite networks test examples of the construction. They do not establish the full comparison of optima.
- **Pages 16–18.** The second score changes slope at $p=t$. In (16), $Z$ is the maximum over the entire prefix. The individual score can be smaller. Rounding follows resizing in the square-block argument.

## Development record

Two issues found while developing the argument were corrected before this version. The diagonal coefficient in (2) is $-(2+p-t)$ on $l^2$. The opposite crossing term enters separately. For earlier edges on the $X$ side, the two endpoint coefficients on page 4 are $2(1-c)+juv$ and $2c+ju(c+v)$. The proof retains $0.54w$. All dependent bounds and transcripts use these coefficients.

These computations cover specific arithmetic, identities, a small exhaustive case and seeded tests. They do not supply a machine-checked proof of the general theorem or independent peer review.

## Build the PDF

Use pdfLaTeX with Latin Modern, AMS fonts, Booktabs, Microtype, Fancyhdr, Hyperref, Xcolor and Geometry. Run `make pdf` from the root. Two passes write `build/Wanless-Third.pdf` without replacing the supplied PDF. Font versions, TeX versions and compilation dates can affect the binary output.

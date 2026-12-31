# Interval computations for review

These files reproduce finite calculations used in the study of four-cycles in regular bipartite graphs. Each checkpoint has its own scripts, integer input data and expected output. The [seven-tenths terminal example](seven/terminal/README.md) explains how a sampled array leads to inequalities that an exact computation can test.

[Papers, page references and verification limits](../docs/intervals.md)

## Running the checks

From the root of the repository use Python 3.11 or later, GNU Make and g++ with C++17 and 128-bit integers. No optimizer, external Python package, network connection or Lean installation is needed for these two targets. The full run takes several minutes and builds four C++ programs in a temporary directory.

```sh
make interval-law
make intervals
```

The first target uses only Make and Python and checks the two records at $3/8$. The second includes both of them plus the [three-eighths proof checks](three-eighths/), which can also be run with `make three-eighths`. It also runs the [eight-elevenths checks](eight-elevenths/) via `make eight-elevenths`. The [neighborhood comparison](around-three-eighths/) runs via `make around-three-eighths` as part of the same suite. The [paired comparisons](paired-transfer/) run via `make paired-transfer`, also part of this suite. The extra proof checks are separate from the 58 historical transcripts. Both targets check the repository manifest before and after replay. The driver compares stdout byte for byte with each recorded transcript and checks that its list covers every transcript.

| Directory | Transcripts | What to inspect |
|---|---:|---|
| [seven](seven/) | 23 | Fixed-ratio checks at $7/10$ and $3/7$, nearby comparisons, scalar estimates, rank and stability diagnostics |
| [uniform](uniform/) | 19 | Two checks of 979,290 coefficients on 27 pieces, a separate 10,530 tests at $2/5$, and repair and transfer calculations |
| [five-sevenths](five-sevenths/) | 16 | Two checks of 1,058,265 coefficients on 27 pieces, damage tests, previous inputs, the connected comparison and the limitation at $3/8$ |

The [joint repair comparisons](joint-seven/) add 14 tests and a padding argument at the preceding deletion. Run `make joint-comparisons` for three coefficient checks, their negative controls and the prefix arithmetic.

The [two-thirds comparisons](connected-thirds/) control a cut with a charge of $.23$ per moved unit. Use `make connected-thirds` for these comparisons, [repair checks](../docs/repair-thirds.md) and the [cut argument](../docs/connected-thirds.md). This is included in `make intervals`.

The [five-eighths comparisons](five-eighths/) give density and shortage bounds used in the [growth argument](../docs/upper-growth.md) and the [proof through five eighths](../docs/five-eighths.md). Use `make five-eighths`. This is included in `make intervals`.

The [comparisons at quotient two](quotient-two/) and the [parent argument](../docs/three-fifths.md) extend the continuous range through three fifths. Use `make quotient-two` for the ten comparisons, repair checks, cut constants and damaged-witness controls. They also run in `make intervals`. The deletion price additionally needs `make hole-slope`.

The [coupled comparisons](coupled/) are additional exact certificates, also run by `make intervals`. Use `make coupled` for these alone. The [proof](../docs/coupled-cuts.md) gives the layout of the concatenated JSON files, the extra moment tests and the nine expected minima. The companion `make hole-slope` and `make cut-audit` targets use the numerical dependencies of `make replay`.

Counts refer to a single implementation. They do not count distinct graphs or constitute independent mathematical reviews. The main pairs share the witness vectors and mathematical assumptions. Some scripts check refinements, sufficient conditions or small examples.

## Reading a pair of checks

Start with [the five-sevenths primary transcript](five-sevenths/verify.txt) and [the second transcript](five-sevenths/recheck.txt). In each table a row gives the test, rational endpoints, coefficient count and the floor of the minimum corrected scaled control multiplied by $10^{12}$. That last column measures slack in the certificate computation. It has no direct interpretation as a number of squares.

The primary [verifier](five-sevenths/verify.py) and the [second implementation](five-sevenths/recheck.py) consume the same integer arrays in `five-sevenths/cases.json`. The first uses column words and homogeneous expansion. The second uses row multisets, orbit stabilizers and exact Bernstein products. The [driver](replay.py) checks agreement on endpoints, counts and scaled minima. It conducts the corresponding comparisons in `uniform/`. Each directory has its own `cases.json`. A file from one directory cannot be substituted for the other.

## A limitation at three eighths

For $N=11/8$ and $e=117/20000$, [these weights](five-sevenths/relaxation.json) specify a distribution on sampled arrays in a relaxation. The two exact enumerations in [obstruction.py](five-sevenths/obstruction.py) and [crossdual.py](five-sevenths/crossdual.py) verify the indicated inequalities at target $1069/1024$. The conditional fresh-square mean for the all-zero old pattern differs from the global mean. Actual independent sampling would make them equal. This example identifies a limitation of the tested inequalities. It gives neither a graph counterexample nor disconnection at $3/8$.

## Scope of this supplement

The computational records stand on their own as replayable calculations. Deducing disconnection over the combined interval $[2/5,5/7]$ would also require the analytic removal, grouping, repair and equality arguments, plus earlier certificate collections. The replay here does not cover those earlier packages. In particular, the two intervening ranges $[197/400,67/100]$ and $[67/100,9/13]$ rely on the Bridge and Path arguments respectively. A successful run makes no general-degree Lean claim. The [degree-six formalization](../degree-six/README.md) has its own verification path.

The [new proof at three eighths](../docs/three-eighths.md) augments the sampling law with a nonnegative conditional square. The smaller [two-thirds proof](../docs/thirds-terminal.md) includes a new terminal equality computation.

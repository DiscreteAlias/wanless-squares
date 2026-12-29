# Four-cycles in regular bipartite graphs

For a simple $d$-regular bipartite graph with $n$ vertices on each side, which graphs contain the most four-cycles? In the binary adjacency matrix between the two parts, a four-cycle is a two-by-two all-ones submatrix, called a **square**.

[Degree-six proof](docs/degree-six.md) · [Lean source and checks](degree-six/README.md) · [Uniform manuscript](docs/Wanless-Third.pdf) · [LaTeX](docs/Wanless-Third.tex) · [Verification](docs/verification.md) · [Related work](docs/related-work.md)

**Status · 27 December 2026.** The degree-six result has a complete Lean 4.19.0 proof. The uniform result below is a separate working manuscript. Both await external review. The general problem across all degrees remains open in this repository.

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

## Complete components through one third

Write $n=qd+r$ with $0\le r<d$. A copy of $K_{d,d}$ uses every incident edge of its vertices, so a full $d$ by $d$ block is automatically a component. [Wanless's Conjecture 1](https://users.monash.edu.au/~iwanless/papers/complementDM.pdf#page=10) asks whether every maximizer contains such a component once $n\ge 2d$.

The manuscript gives a proof of the following partial result, uniform in both $d$ and $q$.

> If $q\ge 2$ and $3r\le d$, every maximizer contains **at least $q-1$ complete components** $K_{d,d}$. For $r>0$ the last component is the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per side.

If $r=0$, all $q$ components are complete. If $r>0$ divides $d$ in the stated range, the result determines the entire matrix up to independent permutations of rows and columns. At $r=d/3$, the last component is the complement of four copies of $K_{d/3,d/3}$.

## The first positive endpoint

Take $d=3$ and $n=7$. The proposed maximizer has a full three-by-three block and a four-by-four block missing a permutation matrix. They contribute nine and six squares, respectively. There are $\binom{7}{3}^2\,4!=29{,}400$ ways to choose the labelled matrix.

The [standalone enumeration](checks/seven.py) finds the maximum without assuming the theorem. It fixes the first row by symmetry, visits 3,152 multisets of the other six rows, then restores the multiplicities. The [full distribution](logs/seven.txt) accounts for **68,938,800 labelled matrices**. All 29,400 maximizers have a complete component.

## A bound for every remainder

For $q\ge3$, a maximizer has $q-2$ disjoint $d$ by $d$ blocks with **fewer than $0.452d^2$ missing entries in total**. The bound also applies to a matrix with at least the square count of the recursive construction on page 2. Page 16 gives a separate partition with few crossing edges. The two partitions can differ.

Even a small total deficit can leave a missing entry in every block. The bound by itself leaves the uniform problem above $r/d=1/3$ unresolved.

## Reading the uniform manuscript

| Pages | Main step |
|---|---|
| 2–7 | Select rectangles with possibly unequal sides and account for edges to previously removed groups. |
| 8–11 | Count walks crossing the partition, balance its sides and show that a nonempty cut can be improved. |
| 12–15 | Compare optimal moments on two oversized components by cloning a row and a column and filling missing entries by a flow. |
| 16–18 | Use a second selection rule to control the cost of resizing for arbitrary remainders. |
| 19 | Identify the remaining obstacles and review limits. |

## Reproduce the uniform checks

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

## Interval computations for review

The [interval checks](intervals/README.md) reproduce 58 numerical records, including two exact tests of a limitation at $3/8$. Run `make intervals` with Python 3.11+ and g++ for the full suite, or `make interval-law` for the two tests alone. These computations leave the graph reductions and earlier certificates to be reviewed separately. The Lean theorem above is specific to degree six.

## Scope and attribution

Lunars Research developed the arguments with AI assistance. OpenAI models contributed to mathematical derivation, formalization, adversarial testing and writing. A separate Claude reconstruction contributed to the degree-six investigation. The formal statement, code and verification steps are available here for scrutiny. Internal checks do not establish priority or independent peer review.

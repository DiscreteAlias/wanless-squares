# Four-cycles in regular bipartite graphs

For a simple $d$-regular bipartite graph with $n$ vertices on each side, which graphs contain the most four-cycles? In the binary adjacency matrix between the two parts, a four-cycle is a two-by-two all-ones submatrix, called a **square**.

[Manuscript (PDF)](docs/Wanless-Third.pdf) · [LaTeX](docs/Wanless-Third.tex) · [Verification](docs/verification.md) · [Related work](docs/related-work.md)

**Status — working proof for independent review, 26 December 2026.** The general conjecture remains unresolved here. OpenAI language models contributed to the argument, writing and checks. The manuscript has not been independently refereed or formally verified.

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

Even a small total deficit can leave a missing entry in every block. Proving the complete-component statement above $r/d=1/3$ requires another argument.

## Reading the proof

| Pages | Main step |
|---|---|
| 2–7 | Select rectangles with possibly unequal sides and account for edges to previously removed groups. |
| 8–11 | Count walks crossing the partition, balance its sides and show that a nonempty cut can be improved. |
| 12–15 | Compare optimal moments on two oversized components by cloning a row and a column and filling missing entries by a flow. |
| 16–18 | Use a second selection rule to control the cost of resizing for arbitrary remainders. |
| 19 | Identify the remaining obstacles and review limits. |

## Reproduce the checks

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

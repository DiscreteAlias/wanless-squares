# Wanless squares at degree six

[Overview](../README.md) · [Lean proof](../degree-six/README.md) · [Source problem](related-work.md) · 27 December 2026

The result concerns the number of four-cycles in a regular bipartite graph. The graph has $n$ vertices on **each** side. The associated binary matrix has order $n$. The two all-order inductions below are verified in Lean 4.19.0 and share local lemmas. This note explains their structure. The full proofs, including the small-order calculations, are in the linked Lean files.

## The theorem that Lean checks

Let $A$ be an $n\times n$ binary matrix, $n\ge6$, with every row sum and every column sum equal to six. Let $N(A)$ count all-ones submatrices on an unordered pair of distinct rows and an unordered pair of distinct columns, without a consecutiveness requirement. Define $E(m,0)=0$ and, for $0<k\le m$, set

$$
E(m,k)=
\begin{cases}
J_k\oplus E(m-k,k),&m\ge2k,\\
J_m-E(m,m-k),&m<2k.
\end{cases}
$$

Here $J_k$ is the all-ones matrix. For $n=6q+r$ with $0\le r<6$,

$$
\boxed{N(A)\le N(E(n,6))=225(q-1)+M_r.}
$$

Equality holds if and only if $A$ is obtained from $E(n,6)$ by permuting the rows and columns independently.

| $r$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $M_r$ | 225 | 210 | 204 | 216 | 231 | 300 |
| $H_r$ | 0 | 210 | 384 | 486 | 576 | 450 |

The exact formal target is `Wanless.DegreeSix`. The theorem `Wanless.degreeSix_exact` also gives the displayed numerical maximum. The code uses Boolean entries on the first $n$ natural-number indices. Every finite matrix has such an extension. Both the hypotheses and conclusions inspect only this finite square. A permutation carries forward and inverse maps that preserve the index bounds and are inverse in both directions there. The square count multiplies the four bits with $i<j<n$ and $k<l<n$.

## The six final blocks

Write $\overline{B}$ for the bipartite complement of a square matrix in its own ambient order. Write $tJ_a$ for $t$ diagonal copies of $J_a$. After removing $q-1$ complete blocks from the candidate, the remaining block has order $6+r$.

| $r$ | Final block | Order |
|---|---|---:|
| 0 | $J_6$ | 6 |
| 1 | $\overline{I_7}$ | 7 |
| 2 | $\overline{4J_2}$ | 8 |
| 3 | $\overline{3J_3}$ | 9 |
| 4 | $\overline{J_4\oplus\overline{3J_2}}$ | 10 |
| 5 | $\overline{J_5\oplus\overline{I_6}}$ | 11 |

These entries expand the successive division remainders in [Wanless (1999), Section 3, pp. 200–201](https://users.monash.edu.au/~iwanless/papers/complementDM.pdf#page=10). At remainder zero the full matrix has $q$ copies of $J_6$. In [Paper.lean](../degree-six/Wanless/Paper.lean), `structureSix` characterizes maximizers using these six explicit matrices. The proof first verifies every entry in the last block and then inducts on the number of leading blocks. The direct conclusion `conjectureOneSix` produces two injections of six indices with the exact neighborhoods of every vertex on both sides.

### What constitutes a cycle

In a simple bipartite graph a four-cycle has exactly two vertices on each side. There are exactly four possible edges between them, so its vertex set determines the undirected cycle. [Cycles.lean](../degree-six/Wanless/Cycles.lean) proves that every such set corresponds to a unique increasing rectangle, and conversely. It proves invariance even for a graph isomorphism that does not preserve the sides. The resulting theorem `FiniteSix.best_iff_graphIso` matches the isomorphism convention on p. 192 of the source.

## The counting identity

For row overlaps $c_{ij}$ write $f(a)=a(6-a)$, $\phi_i=\sum_j f(c_{ij})$ and $F=\sum_i\phi_i$. The diagonal contributes zero. Lean proves $F+4N=150n$ and the candidate cost $F(E(n,6))=H_r$. Matching or improving the candidate therefore means $F\le H_r$.

## 1. Chain repair

**Checked statement.** For every $n\ge12$, if a regular matrix contains a chain and has no isolated $J_6$, there exists a regular matrix $B$ of order $n-6$ with $N(A)\le N(B)+224$. The intermediate construction gains at least one square before deleting the new block. The formal proof gives that intermediate statement as `repair_gain`.

Let $S$ be the support of five identical rows. The exceptional row $a$ uses five columns of $S$, misses $x\in S$, and uses $y\notin S$. Each column of $S$ has one slot beyond the five identical rows. Exactly one additional row $b$ uses $x$, and it uses no other column of $S$.

1. Remove $ay$ and $bx$. Neither occurs in a square. Any other user of $y$ shares only $y$ with $a$ because the five shared columns of $S$ are full. The remaining users of $x$ are the five copies, each meeting $b$ only at $x$.
2. If $by$ is absent, insert it. Otherwise choose a row $u$ missing $y$ outside the five copies and $a$. Excluding the five current users of $y$, the five copies and $a$ forbids at most eleven rows. The row $b$ already uses $y$. Thus $u$ is distinct from $b$ and has degree six. Choose a neighbor $v$ of $u$ missed by $b$, which has degree five. Remove $uv$ and insert $uy,bv$. Neither insertion can destroy a square.
3. Insert $ax$. The five copies and $a$ now form an isolated $J_6$. This insertion creates exactly $5\cdot5=25$ squares.

The deletion of $uv$ can cost at most 24 squares. All 25 possible squares through an edge would force six identical rows on the same six columns and hence a forbidden block. Earlier deletions can only reduce the number of affected squares. Deleting the new complete block loses 225 squares after an improvement of at least one. This gives the stated loss bound and $F(B)+4\le F(A)$.

**What was counted during the edits.** Even when some degrees are deficient, the proof tracks $\sum_{i\ne j} c_{ij}(c_{ij}-1)$. A single occupied edge $ik$ contributes a change of four times $\sum_{j\ne i} A_{jk}(c_{ij}-1)$, where terms with $A_{jk}=0$ vanish. This avoids applying the regular-matrix cost identity to a deficient intermediate matrix.

**Sharpness check.** A legal choice at order 25 gives $791\to567$ squares and $586\to582$ in cost. Lean checks the concrete endpoint matrices, the starting chain, absence of a block, and the 24 squares through the selected edge. The Python reconstruction also checks the prescribed edit. This demonstrates sharpness for an allowed choice. It makes no claim that the best available choice on this input loses 224.

## 2. Uniform transfer inequality

**Checked statement.** At every order, a regular matrix with neither an isolated $J_6$ nor a chain satisfies $3F\ge80n$. No connectedness assumption is used.

Group rows with identical supports into classes. An exterior contact of row $i$ is an overlap with a row outside its class. Its mass is the number of shared columns. Work in units of $6F$, so the target per row is 160. For each ordered pair, a sender in a class of size $t\le2$ pays the following amount **to one row** of a receiving class of size $s$. The columns are the pair overlap $a$. All unlisted payments vanish.

| Receiving class $s$ | $a=1$ | $a=2$ | $a=3$ | $a=4$ | $a=5$ |
|---|---:|---:|---:|---:|---:|
| 3 | 0 | 0 | 0 | 0 | 12 |
| 4 | 0 | 0 | 0 | 8 | 27 if $t=1$, 20 if $t=2$ |
| 5 | 0 | 8 | 28 | 56 | Excluded |

Larger classes send nothing. Summing the row inequalities cancels the incoming and outgoing amounts exactly.

### Receivers

Each row of a class of size $s$ has exterior contact mass $6(6-s)$, since each of its six columns has $6-s$ other users outside the class. The cap on a positive contact is five, reduced to four for a class of five by the chain exclusion. For ordinary contacts, use $Q_s(a)=6f(a)+\operatorname{rate}(1,s,a)$. At overlap five a smaller payment is possible only when the two classes fill the shared columns. Handle this separately.

For ordinary contacts let $h$ be the cap and let $P_s(b)=\lfloor b/h\rfloor Q_s(h)+Q_s(b\bmod h)$. Lean verifies the one-step inequality $P_s(b+a)\le P_s(b)+Q_s(a)$ over the required small integer range, then inducts on the entire row list. At total mass $18,12,6$ the respective bounds are $180,162,160$.

In the special case, the two classes have sizes $s$ and $6-s$ and share five columns. All other exterior contacts have overlap at most one. For $s=3$ the pattern is $555111$ and the adjusted per-row total is 180. For $s=4$ it is $5511$ and the adjusted total is 160.

### Senders

Column capacity forbids three distinct classes with combined multiplicity above six from occupying one column. This is the key constraint on simultaneous claims.

- **A five-contact with a large class.** A positive claim from another receiving class would need at least two columns disjoint from the five already used. Indeed, the three classes would have at least $1+3+3=7$ rows. The sixth column belongs to six rows and none of the partner class. Counting that class and the nontwins in this column gives $\phi_i\ge5s+5(6-t)$. After all payments the sender retains at least 160, including the tight twin case against a class of four.
- **A four-contact with a class of five.** The sender is a singleton. The four shared columns are full. Every other exterior overlap is at most two. The five recipients together leave a net $5(48-56)=-40$. The remaining contact mass is $30-20=10$ and leaves at least 20 per unit, giving a net of at least 160.
- **All other senders.** A singleton retains at least six per unit on mass 30. A twin retains at least ten per unit on mass 24 with a discount of 20 for each overlap of five. There are at most four such overlaps, so $10\cdot24-20\cdot4=160$ suffices.

The code uses inequalities with nonnegative integers throughout. It keeps charges and credits on opposite sides whenever the net could be negative. This proves the reserve for each actual matrix row. The sum proves $6F\ge160n$.

## 3. How the theorem closes

**`Wanless.degreeSix`** applies the original conditional induction to `repair_proved` and `transfer_proved`. The induction reduces the proof to the two premises in [Assembly.lean](../degree-six/Wanless/Assembly.lean). The later modules [Repair.lean](../degree-six/Wanless/Repair.lean) and [Complete.lean](../degree-six/Wanless/Complete.lean) supply their proofs.

**`Wanless.degreeSix_direct`** gives a second induction. For orders through 11 it uses the established bases. A complete block reduces the order by six. A chain without a block would give a strictly better matrix with a block, contradicting the bound for the smaller order. In all other matrices the uniform estimate is strict against $H_r$ except at orders 14, 15 and 16. There the verified block-free ceilings are 427, 438 and 454, below 429, 441 and 456. This second proof avoids the fourteen-order list and its computational reduction. It shares the core geometric and counting lemmas with the first proof.

## 4. Independent checks

A second finite encoding counts a filtered list of rectangles with no duplicates. [Translation.lean](../degree-six/Wanless/Translation.lean) proves the equivalence of the two statements without importing the extremal proof. [Consequences.lean](../degree-six/Wanless/Consequences.lean) then transports both inductions. All proof inputs are Lean terms.

A [separate finite calculation](../degree-six/checks/independent.py) minimizes the reserve by filling the slots in the six columns supporting a fixed row. A contacting class of multiplicity $t$ consumes $t$ slots on each of its chosen columns. Each step selects a column of greatest remaining capacity, tries every allowed class meeting it, and sorts the residual capacities. Each actual completion has such a next class. Permitting exterior constraints to be ignored enlarges the feasible set. The five class sizes give minima $160,160,180,160,160$. A second calculation checks small orders using overlaps inside and outside a pivot row. Neither calculation is used to build the proof.

The [verification guide](../degree-six/README.md) gives the precise commands, dependencies and limits. These checks concern degree six only. No conclusion about maximizers of the permanent is asserted.

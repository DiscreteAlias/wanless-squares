# A finite reduction at the ratio 27/10

**Proposition, computer-assisted.** For every integer $t\ge1$, every binary matrix $A$ of side $27t$, row and column sums $10t$, and real rank at most eight satisfies
$$
\Phi(A)\le22566t^4.
$$
Equality holds precisely for the Euclidean candidate up to separate permutations of the shores. This includes arbitrary numbers of row and column types. The candidate has rank eight. A non-Euclidean graph scoring at least as well would need rank at least nine.

**Reduction.** Identifying copies of identical rows and columns preserves rank. If the reduced matrix is not square invertible, apply the strict rational reweighting of Lemma 2. It preserves the ratio, improves the normalized trace and strictly reduces the total number of types. Its new reduced matrix is a submatrix of the preceding reduced matrix, so rank cannot increase. Iterate until the reduced matrix is invertible. Connectedness need not survive. Consequently an upper bound on all invertible cores of order at most eight suffices, and equality in the original graph requires that no strict reweighting was used.

**Determinant bound.** Let the invertible core be $B$ of order $m$. The forced normalized column weights $b=B^{-1}\mathbf1$ have sum $27/10$, so Cramer's rule gives $|\det B|=10h$ for an integer $h\ge1$. The determinant lemma yields
$$
 |\det(J-B)|=|1-27/10|\,|\det B|=17h.
$$
For any binary matrix $C$ of order $m$, border $J-2C$ by an initial row and column of ones. Subtracting the initial row from the others gives determinant magnitude $2^m|\det C|$, bounded by $(m+1)^{(m+1)/2}$ by Hadamard. Thus $m\le6$ is impossible, since the bound for $|\det C|$ through order six is less than 15. For $m=7$ the bound is 32, giving $h=1$. For $m=8$ it is below 77, giving $1\le h\le4$.

**Enumeration.** Give the core integer weights $a'=10h B^{-\mathsf T}\mathbf1$ and $b'=10h B^{-1}\mathbf1$ by Cramer's rule. Each weight lies in $[1,10h]$ by the line-sum conditions and nonzero rows and columns. Each vector sums to $27h$. The enumeration proceeds as follows.

1. Sort the column weights and generate every such partition of $27h$. The legal row masks are exactly the subsets of weight $10h$.
2. Discard a partition only if the masks do not span $\mathbb R^m$. Choose every unordered set of $m$ distinct legal masks, an exhaustive list up to permutations of rows. Permutations of equally weighted columns may still produce duplicate records.
3. Keep matrices of determinant magnitude $10h$ with the unique solution of $B^{\mathsf T}a'=10h\mathbf1$ strictly positive. Compute
$$
 \Phi_h=\sum_{i,j}a'_i a'_j\left(\sum_k b'_k B_{ik}B_{jk}\right)^2.
$$
Compare with $22566h^4$, since $F(27,10)=2\cdot10^4+7^4+2\cdot3^4+3\cdot1^4=22566$. Test each tie by the recursive definition of the Euclidean candidate. For a complete block the corresponding row and column types have weight equal to the current degree, and removing them does not merge the remaining types. A complement preserves types. These checks therefore work directly on the weighted core.

| Order | h | Partitions | Spanning | Row sets tested | Feasible | Connected | Ties | Maximum trace |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 1 | 239 | 2 | 2 | 2 | 2 | 0 | 20,962 |
| 8 | 1 | 258 | 73 | 256,043 | 3,805 | 3,507 | 1 | 22,566 |
| 8 | 2 | 13,814 | 87 | 256,081 | 48 | 40 | 0 | 345,632 |
| 8 | 3 | 168,074 | 73 | 256,043 | 0 | 0 | 0 | — |
| 8 | 4 | 1,051,408 | 87 | 256,081 | 0 | 0 | 0 | — |

The only tie is Euclidean. Among **connected invertible cores** of order at most eight the largest normalized trace is $22126/10^4$, attained at order eight and $h=1$. That stronger numerical bound is not asserted for connected matrices whose reweighting may disconnect them.

**Reproduction.** From this directory, run the following with assertions enabled.

```sh
g++ -std=c++17 -O3 -Wall -Wextra lowtypes.cpp -o lowtypes
./lowtypes > replay.out
cmp lowtypes.txt replay.out
```

The code uses fraction-free elimination with exact divisibility checks. The minors are bounded by Hadamard. Even an augmented minor containing the right-hand side has magnitude below $40\cdot8^4$, so products and differences fit signed 64-bit arithmetic. A second execution using undefined-behavior sanitization gave identical output.

## Other quotients at the same fractional remainder

For every $q\ge2$, at side $(10q+7)t$ and degree $10t$, the real rank is at least $q+5$. At this minimum rank the maximum normalized trace is exactly $q+0.0962$, below the Euclidean value $q+0.2566$.

To see this, perform strict rank-nonincreasing reweighting to obtain an invertible core of order at most $q+5$, assuming the original rank is at most that bound. Strip every complete component, decreasing order and ratio by one each time. Write the remaining order as $m'$ and ratio as $q'+0.7$. Then $q'\ge1$, since the residual is nonempty and positive regular. A singleton row would have its incident column of weight one. Every row visiting this column would then equal that singleton, impossible for an invertible core unless this is an isolated complete block. Thus all row support sizes are at least two. Summing the column constraints gives
$$
 2(q'+0.7)\le\sum_i a_i\lvert\operatorname{supp} B_{i,*}\rvert=m'\le q'+5.
$$
Therefore $q'\le3$. If $q'=1$, append a single complete block to obtain ratio 2.7 and order at most seven. This is impossible since the only feasible cores there are connected. For $q'=2$ the sole possible order is seven and the maximum normalized trace is 2.0962. For $q'=3$ the order must be eight. The same determinant bound reads $27h\le76$, so $h=1,2$. The companion quotients.cpp enumerates these cases by replacing the total weight by $37h$. There are three row sets tested for each h, only two valid at h=1, none at h=2. Both valid cases are the preceding order-seven cores with a complete block appended, since those two already give distinct sorted representatives. Their maximum trace is 3.0962. This proves the bound, attained by adjoining $q-2$ complete blocks to the displayed order-seven maximizing example.

The Euclidean construction has rank $q+6$ by adjoining $q-2$ complete blocks to the rank-eight core. This minimum-rank result does not handle that next rank for every quotient. The companion quotients.txt also gives all rank-at-most-eight tests up to q=7. For higher q there can be no such rank.

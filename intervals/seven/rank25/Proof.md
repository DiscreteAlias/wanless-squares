# A sharp gap for all quotients at remainder 7/10

For q,t positive integers, side (10q+7)t and degree 10t, let the real rank be at most q+6. The Euclidean normalized trace is q+0.2566. Every other matrix has normalized trace at most q+0.2546. Both bounds are attained for every t.

Apply the strict rank-nonincreasing reweighting lemma until the reduced matrix is invertible. Strip every complete block, subtracting one from the ratio, normalized trace and rank. The residual ratio N = k+0.7 is at least 1. Write m for its order and a,b for the positive normalized weights solving B b = 1 and B^T a = 1. A weight 1 forces a complete block because any row visiting such a column must be a singleton, and no rows are equal. Thus all weights are strictly between 0 and 1 and all supports have size at least two. Summing column constraints gives 2N ≤ m ≤ k+6, so k ≤ 4.

Pair weights x and 1−x in b maximally, ignoring halves. Let U count remaining nonhalves. On each complementary class assign sign +1 to the more frequent value and −1 to the less frequent value, breaking ties arbitrarily. Assign zero to halves. The sum of the signs is U. A two-element row has zero sign sum. A row of support size r ≥ 3 has sign sum at most r ≤ 3(r−2). Summing with coefficients a_i gives U ≤ 3(m−2N). Also U cannot vanish since N differs from m/2.

Let d = 10h be the least common denominator of b. This multiple of 10 divides |det B| by Cramer's rule. Since |det(J−B)| = (N−1)|det B|, the binary Hadamard bound gives max(10,10k−3) h ≤ floor((m+1)^((m+1)/2)/2^m). For m=4 through 10 these bounds are 3,6,14,32,76,195,521. The bound follows by bordering J−2B with ones and subtracting its first row.

The program cores.cpp generates the U unmatched weights as sorted integers between 1 and d−1, excluding halves and complementary pairs. Their sum is dN−(m−U)d/2. It inserts each possible sorted multiset of pairs and fills all remaining slots with halves, retaining only primitive weights. It chooses every set of m distinct masks of weight d, requiring each column to be covered twice and the legal masks to span. It solves B^T a = 1 and keeps positive solutions. Equal-weight permutations can duplicate records. For each pair of rows the score adds their weights' product times the square of their common column weight.

| k | m | Spanning partitions | Sets | Feasible | Maximum | Maximum excluding Euclidean |
|---|---|---|---|---|---|---|
|1|6|0|0|0|—|—|
|1|7|12|6319|306|1.2566|1.2546|
|2|7|2|2|2|2.0962|2.0962|
|2|8|72|242546|3547|2.2126|2.2126|
|3|8|0|0|0|—|—|
|3|9|63|392382|1137|3.1762|3.1762|
|4|10|9|72226|30|3.7938|3.7938|

The sole tie has column weights (1,1,1,1,3,3,7)/10, row masks (63,71,75,77,78,80,96) in increasing order with the first column the low bit, and row weights (7,1,1,1,1,3,3)/10. This is the Euclidean core. In the expanded matrix its 7 by 7 corner is zero, the two cross rectangles are full, and the remaining square is the direct sum of two full 3 by 3 blocks and J4−I4 up to permutations.

A strict reweighting cannot end at this tie with q−1 complete blocks adjoined. Its rank is q+6 so the last reweighting cannot have decreased rank. If it deleted rows, no columns could have merged because the deleted rows lay in the span of those retained. The unchanged column weights admit exactly the existing q+6 row masks of weight one. Besides the full-block singletons, one can take the 7 with a 3 or with three 1s, or take all entries except the 7 at scale ten. Thus there was no additional distinct row to delete. The transposed argument covers deleted columns. This proves the sharp gap even before reweighting.

The second bound is attained by masks (63,71,73,74,81,84,96), row weights (7,1,1,2,1,2,3)/10 and column weights (1,1,1,2,2,3,7)/10, adjoining q−1 complete blocks and scaling. The program checks this witness.

## Reproduction

Run with assertions enabled.

```sh
g++ -std=c++17 -O3 -Wall -Wextra cores.cpp -o cores
./cores > replay.out
cmp cores.txt replay.out
```

Elimination modulo 65537 is exact for rank since every relevant binary minor has magnitude at most 521. Every nonzero inverse is checked. Given T = |det B|, Cramer's rule gives each entry of T a as a signed binary determinant recoverable by the centered residue. The score denominator is d²T² ≤ 140²·521² and the numerator is at most 100 times this bound. All products with 10000 fit in signed 64 bits. Comparisons of two scores use 128 bits. A replay under undefined-behavior sanitization matched.

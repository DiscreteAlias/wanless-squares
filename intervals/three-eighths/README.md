# Three eighths

Run `make three-eighths` in the repository root. The independent [reconstruction](reconstruct.py) uses the [integer weights](../five-sevenths/relaxation.json) without importing either prior checker. It partitions all 1,048,576 labeled arrays by adjacent swaps and sums over completions of each labeled event. Use `python3 -I -B intervals/three-eighths/reconstruct.py --exact` for full fractions.

At side $11/8$ and deficit $117/20000$, the separator on [page 24](../../docs/Wanless-Five-Sevenths.pdf#page=24) passes the specified constraints. Each label gets its orbit's weight. The floors of $10^{12}$ times the trace statistic, the least conditional square mean and the zero-pattern square mean are respectively 1043979075195, 1043955331858 and 1043991510153. The original 2,576 degree entries represent 2,514 symmetry classes. A positive probability for every orbit and the strict mean gap exclude a certificate with the original signs. The tests are indexed by the original program. They do not exhaust all consequences of sampling.

## Two additional necessary conditions

1. Condition on the orientation and the first two sampled rows and all five column indices. With $p=8/11$, the conditional expectation of $(p-D_{31})(p-D_{42})$ is nonnegative by the degree caps and independence of the two fresh row indices. Multiply by any indicator on the old two-by-five array. The witness fails for 374 of 1024 labeled events, in 31 of 112 symmetry classes for distinct marked columns. The event with old rows `10111` and `10000` gives a mean with floor −37965715 after scaling by $10^{18}$.
2. Condition on the orientation and the four row indices. Write $h_i$ for the probability of column word $i$ with the first row in the low bit. Fresh columns are conditionally independent. For any words $a,b,c,x,y$,

   $$\mathbb E[h_a h_b h_c(h_x-h_y)^2]\ge 0.$$

   This is a linear inequality on three exact labeled arrays. For $(a,b,c,x,y)=(7,11,15,13,6)$ their zero-based orbit indices in the witness are 1045, 929 and 1022. The per-label weights satisfy $z_{1045}+z_{929}-2z_{1022}<0$. This test needs neither a degree cap nor a fixed global square mean.

Both arguments allow repeated sampled vertices. Excluding a single distribution does not prove the trace bound. A sufficient test must exclude every putative violating graph.

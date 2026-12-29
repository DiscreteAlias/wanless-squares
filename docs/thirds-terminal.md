# A sharp comparison at side 8/3 and the two-thirds equality case

[Verification](../intervals/three-eighths/) · [Earlier Peeling argument](earlier/Wanless-Peeling.pdf) · [Removal estimate](earlier/Wanless-Variable.pdf#page=2)

**Status.** Computer-assisted proof for review. This reconstructs the exact two-thirds result with new witnesses. It uses the written removal inequality from Variable and the identification argument from Peeling. The computations here are sufficient for the stated result without the missing numerical archives. The older shifted interval and connected optimum are separate issues.

Give every vertex mass $1/d$. Matrix products integrate repeated indices. Write $N$ for the mass of one shore, $|M|$ for edge mass, $e=N-|M|$, $K=MM^\top M$, and $T=\langle K,M\rangle$ for the trace divided by $d^4$. In this note all matrices are binary and line degrees are at most one.

## Terminal inequality

At $N=8/3$ the bounds below hold on closed intervals. A cap is entrywise, including at zero entries. Decimal constants are exact.

| Witness | Deficit | Hypothesis | Upper bound for $T$ |
|---|---|---|---|
| [sharp](../intervals/three-eighths/sharp.json) | $[0,.005]$ | none | $20/9-.295e$ |
| [tail](../intervals/three-eighths/tail.json) | $[.005,.18]$ | none | $20/9-.295e-10^{-9}$ |
| [thirds1](../intervals/three-eighths/thirds1.json) | $[.095,.24]$ | $K\le1-Z$, $0\le Z\le.122$ | $20/9-2.25Ze-10^{-9}$ |
| [thirds2](../intervals/three-eighths/thirds2.json) | $[.24,.445]$ | same | $20/9-2.25Ze-10^{-9}$ |

In particular the first two rows give a single bound with slope $.295$ on $[0,.18]$. This is useful even when the true degree bound is strictly below one.

Run `make three-eighths`. The [column program](../intervals/three-eighths/terminal.py) and [row program](../intervals/three-eighths/terminalrows.py) independently verify each bound with the [orbit tests and interpolation](../intervals/three-eighths/README.md). No conditional column square is needed at this side. The sharp witness stores the 5,503 weights in the no-cap order as pairs of zero-based indices and nonzero numerators over a common denominator. At zero deficit the orbit slack may vanish, so no uniform correction is subtracted for that witness. Nonnegative slack still implies $T\le B$, since $T>B$ would give strictly negative expectation to $B-F-R$. The other three files use denominator $10^8$.

To find the sharp certificate we sampled the model below by enumerating all class choices for the nine positions. We imposed zero slack on its support at $e=0$ and searched for positive slack elsewhere and at $.005$. We rounded the nonpivot entries and solved 360 independent equations again over the rationals. The checkers recompute all inequalities including the zero set, so neither the numerical solution nor the choice of pivots is a premise.

## Why the zero set determines the regular graph

At $e=0$ the line degrees all equal one. Take $d=3t$. A model on $8t$ vertices per shore is a complete $3t$ block and a block $R_t$ of side $5t$. On each shore of $R_t$ use classes $P,Q_1,Q_2,Q_3$ of sizes $2t,t,t,t$. Include all pairs between $P$ and the $Q$ classes in both directions, and all pairs within each matching $Q_i$ class. Equivalently $R_t$ is the bipartite complement of a complete $2t$ block and the complement of three complete $t$ blocks on side $3t$. In a regular matrix complementation changes just the fourth power of the constant singular value in the trace. Thus the model has normalized trace $20/9$.

For any optimizer, use the fair orientation and independent four-by-five sampling described in the verification guide. At equality, the degree tests have mean zero by regularity. The fresh rectangle tests have mean zero by $T=20/9$, and the transpose and fresh-edge identities hold. Thus the nonnegative slack has mean zero. There are exactly 361 orbits where it vanishes. On these columns the test matrix has rank at least 360 over the rationals. The two programs use elimination in opposite orientations modulo 1,000,003 and 1,000,033. They clear the degree-test coefficients with $64$, the fresh-edge identity with $8$, and the fresh-square identity with $1024$, since $(20/9)(3/8)^4=45/1024$. A nonzero minor modulo either prime is nonzero over the rationals. The model gives a nonzero solution, so the kernel is one-dimensional. Normalization by orbit masses forces the same labeled probabilities as the model.

Here are the details converting that law back to the graph, following [Peeling, pp. 11–12](earlier/Wanless-Peeling.pdf#page=11). In units of the current degree take three independent rows $i,j,k$. Among columns missing $i$, let $V$ be the product of the masses hitting just $j$, just $k$ and both. For row overlap $s(i,l)$ put

$$D_i=\int s(i,l)(1-s(i,l))\,dl.$$

Both $\mathbb E V$ and $\mathbb E[V D_i]$ are determined by the law. The product uses three columns. The fourth row and two more columns recover the overlap and its square, multiplying probabilities by the known side masses.

In the model $\mathbb E V>0$ and $V D_i=0$. Indeed $j,k$ must overlap without being twins. For different $Q$ classes the three required sets before excluding $i$ are the two corresponding $Q$ classes and $P$. Every row of $R_t$ covers one of these sets. For a $P,Q_j$ pair the common class is $Q_j$ and one exclusive class is $P$, again ruling out every first row in $R_t$. A first row in the complete component works. Hence any graph with this law has, in at least one orientation, a row with $D_i=0$. Its overlaps are zero or one. The rows sharing any neighbor with it have identical neighborhoods, and regularity makes them a complete component.

After removing a known complete component, the residual law is determined. For every subarray split the sampled positions according to membership in that component. The term where all draws avoid it has a known positive coefficient. Every other term is zero or uses a smaller residual array with known coefficient. Induction on the number of draws recovers the law, also under the fair orientation because the block is square. Complementing flips all bits. The new model has a complete $2t$ block beside three classes with all off-diagonal pairs present. The same $V$ argument applies since two different classes have as their common and exclusive sets the three classes. Remove the complete block and complement again. The final degree-$t$ graph on side $3t$ has normalized trace three in units of its degree. Every row overlap is then zero or one, by equality of the integrals of the overlap and its square. This gives three complete blocks. All these identifications are unchanged by transposition.

## Arbitrary quotients

For $q\ge2$, $n=(3q+2)t$, $d=3t$, the maximum fourth trace is $(81q+18)t^4$. The unique maximizing class up to independent shore permutations consists of $q-1$ complete blocks and $R_t$.

To prove this, begin with a regular competitor of normalized score at least $q+2/9$, attained by that construction. Delete $q-2$ heaviest whole unit squares with their lines. Write $u$ for the current square's hole mass, $h$ for the change of deficit, and $E$ for the trace loss beyond one. We use only the analytic removal lemma of [Variable, pp. 2–3](earlier/Wanless-Variable.pdf#page=2), building on [Peeling, pp. 3–5](earlier/Wanless-Peeling.pdf#page=3),

$$E\le f(u)h,\quad f(u)=2u(1+u)\quad(u\le1/8),\qquad E\le2(1-u)h-u^2.$$

For a prefix put $Z=\max u$ (initially zero) and $W=\sum(-h)_+$. Summing the first bound on increases and the second on decreases gives $\sum E\le f(Z)e-1.45W$ when $Z\le1/8$. Before each deletion the current side $N$ is at least $11/3$. Padding two neighborhoods to unit size gives the cap $K\le1-u$. Hence

$$N-4/9-f(Z)e\le T\le(1-u)(N-e).$$

Since $1-f(Z)>(4/9)/N$, this forces $u\le(4/9)/N<.122$, proving the prefix hypothesis inductively. At side $8/3$ the inherited cap $1-Z$ persists under deletions. Thus $(1-Z-f(Z))e\le4/9-(8/3)Z$, giving $e\le4/9$ since $8/3>(3+2Z)4/9$.

If $e\ge.095$ the last two terminal rows contradict the prefix bound since $f(Z)\le2.25Z$. For smaller deficits $.295> f(.122)$ forces $e=W=0$. Every change is then zero. The starting score and terminal upper bound give $\sum E\ge0$, while the second removal bound gives $\sum E\le-\sum u^2$. Hence every $u=0$. The deleted units are complete components. Apply the preceding regular equality classification at $8/3$ to finish.

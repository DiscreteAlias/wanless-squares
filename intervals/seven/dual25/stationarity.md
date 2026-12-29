# Simultaneous prices for near-maximizers over all scales

Fix a rational side-to-degree ratio $m>1$. Let $A$ be a binary $n$ by $n$ matrix with line sums $d$, where $n/d=m$. Give every vertex on either shore mass $1/d$ and use these weights in all integrals, norms and matrix products. Write

$$
 \Psi(A)=d^{-4}\operatorname{tr}((AA^\top)^2)_{\rm ordinary}
          =\iint (AA^\top)_{ik}^2\,di\,dk,
 \quad K=AA^\top A,\qquad
 Q(s)=\|As\|_2^2,\quad Q'(t)=\|A^\top t\|_2^2 .
$$

Here $s$ is a column-indexed profile of a potential row and $t$ is the analogous profile of a column. Let $v_i$ and $w_j$ denote actual rows and columns. Put $Q_i=Q(v_i)$ and $Q'_j=Q'(w_j)$. All entries of $K$ and all profile scores for $0\le s,t\le1$, $\int s=\int t=1$ are between 0 and 1. Let $U_m$ be the supremum of $\Psi$ over all finite regular binary matrices of ratio $m$, and $\Delta=U_m-\Psi(A)$.

## Claim

There exist column and row prices $\lambda_j,\mu_i$ and one threshold $\theta$, all bounded in absolute value by $8m^2+2$, such that for every unit profile
$$
 \lambda(s):=\int\lambda s\ge Q(s),\qquad
 \mu(t):=\int\mu t\ge Q'(t).
$$
Set $R_{ij}=2K_{ij}-\mu_i-\lambda_j$ and $x_+=\max(x,0)$. Then
$$
 \int [\lambda(v_i)-Q_i] \,di+
 \int [\mu(w_j)-Q'_j] \,dj+
 \iint \big[A(\theta-R)_+ +(1-A)(R-\theta)_+\big]
 \le \sqrt{80}\,m^2\sqrt{\Delta}. \tag{1}
$$
All four terms are nonnegative and the profiles can vary arbitrarily with $A$. In particular every finite maximizer has all the desired conditions exactly. This does not require a priori bounds on the number of types or the inverse of any reduced matrix.

## Regularization of a fractional competitor

Let $W$ be any finite matrix with entries in $[0,1]$ on shores with rational atom masses summing to $m$ each. Let $r$ and $c$ be the $L^1$ errors in its row and column degrees from 1. Then
$$
 U_m\ge \Psi(W)-4m^2(2r+c).\tag{2}
$$
Split atoms until every vertex has mass $1/D$, with $mD$ integral. This preserves scores and errors. First fix all row sums at normalized cost $r$, giving column error at most $c+r$. For a surplus column and a deficient one, move mass between them inside common rows. The sum of available transfers in ordinary units is at least the difference in their sums, since $\min(x,1-y)\ge x-y$. Thus each step can finish at least one column, and repairing the columns costs at most $c+r$ in normalized absolute entry changes. The ordered-rectangle formula bounds the score change by $4m^2$ times the edit mass, by telescoping one factor at a time.

A regular fractional matrix on these equal atoms has ordinary integral margins $D$. It can be rounded to binary without decreasing the score. The fractional entries form a bipartite graph with every nonisolated vertex of degree at least two. Move alternately along a cycle to an endpoint of the feasible interval, choosing the endpoint with at least the current score. Convexity along lines follows by writing $G=XX^\top$ and differentiating $\operatorname{tr}(G^2)$ along $X+uH$. Its second derivative is $2\|HX^\top+XH^\top\|_F^2+4\operatorname{tr}(XX^\top HH^\top)\ge0$ at $u=0$, in ordinary products. Each step removes at least one fractional entry. This proves (2).

## A bounded family of perturbations

Take row removal rates $0\le a_i\le1$ and nonnegative new masses $y_s$ indexed by binary unit row profiles, with $\sum_s y_s=\int a$. Independently take column removal rates $0\le b_j\le1$ and masses $z_t$ with $\sum_t z_t=\int b$. Also take $-A\le Z\le 1-A$ entrywise. These form a compact convex product of three polytopes. Use the residuals and half the first variation
$$
 \begin{aligned}
 p&=Z\mathbf1-Ab+\sum_t z_t t,\\
 q&=Z^\top\mathbf1-A^\top a+\sum_s y_s s,\\
 L&=\sum_s y_s Q(s)-\int a_iQ_i\,di+
       \sum_t z_t Q'(t)-\int b_j Q'_j\,dj+
       2\iint KZ .
 \end{aligned}
$$
For rational data and $0<e\le1$ rational, keep old row masses in fractions $1-ea_i$, insert new row masses $ey_s$, and do likewise on the column shore. Use $A+eZ$ on old pairs, the specified binary profiles on mixed pairs and zero on new pairs. Call this matrix $W_e$. On old rows its degree errors are $ep-e^2Zb$, and the mass of new rows is at most $em$, each with error at most $e$. Thus
$$
 r\le e\|p\|_1+e^2(m^2+m),\qquad
 c\le e\|q\|_1+e^2(m^2+m).
$$
The trace satisfies
$$
 |\Psi(W_e)-\Psi(A)-2eL|\le56m^4 e^2.\tag{3}
$$
To see the bound, normalize each shore to probability and multiply the rectangle expectation by $m^4$. In each of the two row slots choose the original law at parameter zero and the modified law at parameter one, interpolating independently with probability $e$. Do the same in the two column slots. In each of four corner slots independently choose between the original and fully edited old-pair entry with probability $e$ of editing, leaving mixed and new pairs fixed. The expectation is exactly the fractional rectangle product, also when indices coincide. This is the diagonal of a multilinear function on eight parameters with values in $[0,1]$. Its distinct mixed second derivatives are bounded by 2, being differences of four conditional expectations with alternating signs. Along the diagonal the second derivative is at most $8\cdot7\cdot2$ in absolute value. The four vertex derivatives give twice the first four terms of $L$ after restoring the normalization. The four corner derivatives give $4\iint KZ$. Taylor's bound gives (3).

Substituting into (2) yields
$$
 2e\{L-4m^2(\|p\|_1+\|q\|_1)\}
 \le\Delta+80m^4 e^2 .
$$
Density extends this estimate to real data in these rational polytopes and all $0<e\le1$. Use $e=\sqrt{\Delta/(80m^4)}$ for $\Delta>0$, permissible since $\Delta\le m^4$. For $\Delta=0$ let $e$ decrease to zero. This gives
$$
 \sup_{a,y,b,z,Z}\{L-4m^2(\|p\|_1+\|q\|_1)\}
 \le\sqrt{80}\,m^2\sqrt\Delta. \tag{4}
$$

## One use of finite minimax

The expression inside braces in (4) is the minimum of
$$
 L-\int \mu^0p-\int\lambda^0q
$$
over boxes $|\mu^0|,|\lambda^0|\le4m^2$. Finite-dimensional minimax, equivalently linear programming duality on the vertices of the two polytopes, interchanges the maximum and minimum. Choose minimizing prices. The three independent groups of perturbations now maximize separately. Set
$$
 \alpha=\max_s[Q(s)-\lambda^0(s)],\quad
 \beta=\max_t[Q'(t)-\mu^0(t)],\quad
 \lambda=\lambda^0+\alpha,\quad \mu=\mu^0+\beta,\quad
 \theta=-\alpha-\beta .
$$
The binary unit inequalities hold exactly by construction. They imply their fractional versions by convexity of the score, since the fractional unit polytope has only binary vertices. Indeed $\sum_j s_j=d$ is integral, so two fractional coordinates could be perturbed oppositely.

For fixed $a$, insert all mass at a profile attaining $\alpha$. This yields $\int a_i[\lambda(v_i)-Q_i] \,di$, maximized at $a\equiv1$ by the binary inequalities. Columns give the second term in (1). The edit contribution is $\iint(R-\theta)Z$, giving precisely the two remaining terms. The box bounds together with $0\le Q,Q'\le1$ on these profiles imply the stated bounds on prices and threshold. This proves (1).

## Consequences for a global comparison

Write $\eta=\sqrt{80}\,m^2\sqrt\Delta$. Then $0\le\int\lambda-\Psi(A),\int\mu-\Psi(A)\le\eta$ since all degrees are one. Integrating any of the nonnegative errors in (1) over any varying subset costs at most $\eta$. Every unit subset on arbitrarily split atoms has a profile given by the fraction selected in each original atom. The exact price inequality for that profile is the one on the refined shore.

Let $B$ be a proposed fixed-ratio maximizer whose larger versions are its blow-ups. Compare matrices at a common multiple, minimizing $L^1$ edit mass over independent permutations of the two shores. This distance is invariant under further common blow-ups. Any pair of permutations after blowing up induces two doubly stochastic overlap matrices on the old indices. Their cost is bilinear, so minimizing successively over each matrix gives a pair of permutation matrices with no larger cost, by the assignment polytope theorem. The reverse inequality follows by lifting the old permutations.

* If $U_m>\Psi(B)$, every maximizing sequence stays a positive distance from $B$ eventually, by $|\Psi(A)-\Psi(B)|\le4m^2\operatorname{dist}(A,B)$.
* If $U_m=\Psi(B)$ and an actual matrix $A$ ties it but is inequivalent at a common order, the constant sequence at $A$ or any sequence of its blow-ups is maximizing and stays a fixed positive distance from $B$. The conditions in (1) hold with zero error at $A$ and at every such blow-up.

Thus showing that all sequences satisfying (1) with vanishing error and score at least $\Psi(B)-o(1)$ approach $B$ would suffice for the global value and uniqueness, including all finite ties. This is a necessary-condition reduction, with no claim that stationarity alone forces the desired proximity.

## Useful bounds on the same prices

Write $F_i=\lambda(v_i)-Q_i$, $f=\int F_i=\int\lambda-\Psi$, and $g=\int\mu-\Psi$. Let
$$
 e_i=\int A_{ij}(\theta-R_{ij})_+\,dj,\qquad
 h_i=\int(1-A_{ij})(R_{ij}-\theta)_+\,dj.
$$
Then $f+g+\int(e_i+h_i)\le\eta$. Integrating the threshold inequalities on the two parts of row $i$ gives
$$
 \frac{2-\Psi-Q_i+F_i-f-h_i}{m-1}\ \le\
 \mu_i+\theta\ \le\ Q_i-F_i+e_i . \tag{5}
$$
Indeed $\int K_{ij}\,dj=1$ and $\int A_{ij}K_{ij}\,dj=Q_i$. The column counterpart follows by transposition. Integrating (5) once more yields
$$
 \frac{2(1-\Psi)}{m-1}-\frac{f+g}{m}
       -\frac{\int h_i}{m(m-1)}
 \le\theta\le\frac{\int e_i-f-g}{m}. \tag{6}
$$
Since $1\le\Psi\le m$, the limiting thresholds belong to $[-2,0]$. Equations (5) and (6) put the prices in $[-1,3]$ up to total $L^1$ excess $O_m(\eta)$. Exact maximizers obey these smaller bounds pointwise. On a zero cell (5) also implies
$$
 \lambda_j\ge 2K_{ij}-Q_i+F_i-e_i-(R_{ij}-\theta)_+,
$$
and similarly for $\mu_i$. All errors here have total integral $O_m(\eta)$ over zero cells.

For an arbitrary unit column set $Y$ let $u_i=\int_Y A_{ij}\,dj$. Integrating the lower inequality on occupied cells and the upper inequality on empty cells against $1_Y$ gives, with $\int_Y K_i=\int_Y K_{ij}\,dj$,
$$
 \begin{aligned}
 \lambda(N_i\cap Y)&\le 2\int_{N_i\cap Y} K_i-u_i(\mu_i+\theta)+e_i,\\
 \lambda(Y\setminus N_i)&\ge 2\int_{Y\setminus N_i} K_i-(1-u_i)(\mu_i+\theta)-h_i .
 \end{aligned}
$$
These inequalities hold simultaneously for every $Y$ including subsets of refined atoms. In particular the error does not grow with the number of profiles tested.

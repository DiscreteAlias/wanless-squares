# A second terminal estimate for the five- and six-below checks

[Python calculation](../checks/check_five_six.py) · [Five below](multi-deletion.md) · [Six below](shortfall-six.md)

Run `python3 -I -B checks/check_five_six.py`. The calculation uses unbounded integers. It expands the two input schedules, checks the three exceptional quarter limits, tests the support regression at shortfall five and recomputes the numerical comparisons on the 213 rows of `six-below-detail.txt`. These rows are **given**. Their completeness is checked separately by `make shortfall-six-audit`.

## State and corner calculations

With $P=(kd+m)d$ and $D=md^3-F(d,m)$, retain the maximum of
$$
\delta=d^2(P-c)-T_{\rm required}=D+S-d^2c
$$
at each deficiency $c$. A deletion with $t$ holes, increment $j$ and score bound $E$ must have $t(P-c)\le\delta$ and updates $\delta$ by $E-d^2j$. At fixed output $r=c+j$ all hole counts satisfy
$$
\max(2,|j|)\le t\le\min(\lfloor\delta/(P-c)\rfloor,c+r).
$$
The program builds prefix maxima on this interval. For $j\le0$ and $t\le c$ the kernel permits the larger line limit $d$. The smaller limit $d-1$ may be used throughout the first prefix if one also takes the maximum with the larger-limit prefix up to $\min(c,\lfloor\delta/(P-c)\rfloor)$, since the kernel increases weakly with its limit.

For the four corner values $V_{00},V_{10},V_{01},V_{11}$, choose any $u,v$ and set
$$
b=\max_{i,j\in\{0,1\}}(V_{ij}-ui-vj).
$$
The plane $b+u\alpha+v\beta$ majorizes the bilinear interpolation by the corner inequalities. Summing over $e$ holes costs at most $be+ux+vy$. The calculation minimizes this expression over $u\in\{V_{10}-V_{00},V_{11}-V_{01}\}$ and $v\in\{V_{01}-V_{00},V_{11}-V_{10}\}$. At intermediate deletions with $V_{10}=V_{01}$, the same argument uses the three slopes between the values at zero, one and two active ratios. This calculation dispenses with the enumeration of overlap masses. The line estimates scan all permitted exterior degrees.

## Alternate treatment of the retained rows

The [terminal walk estimate](shortfall-four.md#3-counting-the-holes-reachable-from-crossing-edges) subtracts $\lambda g$ at each crossing edge with exterior degree $g$. On summing, the amount to restore on the two shores is
$$
\lambda\left(\sum_z g_z^2 + \sum_w \ell_w^2\right).
$$
The following two ways to handle this quantity are useful on the retained rows.

**At least three deletions.** The subtraction identity holds for any real $\lambda$. When $\lambda<0$ the upper bound on the amount to restore comes from a *lower* bound on the sum of squares. Cauchy's inequality on each set of $m$ exterior lines gives the upper bound $\lfloor\lambda(x^2+y^2)/m\rfloor$ for the two shores together, using an integral price. The single choice $\lambda=-d$ and reciprocal charge $\nu=4d$ suffices on all 200 rows with the original prior score. Thus these comparisons do not require the improved penultimate score.

**Two deletions.** Use only the original regular first-step bound with quarter removal. In particular drop both linked first-step refinements. Put $C$ for the final square and consider either of its sorted degree lists $r_1\le\cdots\le r_m$ with sum $m^2-f$. Write
$$
A(r)=\sum_i(2(m-i)+1)r_i^2.
$$
By the codegree inequality $T(C)\le A(r)$ on either shore. Average the two bounds. On the column shore a crossing degree is at most $\min(G,d-r_i)$, where $G$ is the terminal cap for $X$. Fill these descending caps from the beginning until $x$ edges are assigned, discarding the list if they cannot accommodate $x$. Write $M(r)$ for the sum of the squares of the resulting fills. The sorted crossing degrees have each prefix sum bounded by the smaller of $x$ and the corresponding sum of the largest caps. The filling attains each of these upper bounds, so majorization gives $\sum g_z^2\le M(r)$. Use $y$ and the cap for $Y$ on the row shore.

For any $k$, the sum of the top $k$ column degrees of $C$ is at most the sum of the row degrees each truncated to $k$, by counting ones in the selected columns. Add $\mu\ge0$ times this slack. Thus for nonnegative $\lambda$ the trace and both moment payments together cost at most
$$
\max_{r\ {\rm row}} \left[\tfrac12 A(r)+\lambda M(r)+\mu\sum_i\min(k,r_i)\right]
+
\max_{r\ {\rm column}} \left[\tfrac12 A(r)+\lambda M(r)-\mu\sum_{i=m-k+1}^m r_i\right].
$$
Round the sum down. For $c=43$ take $(k,\mu)=(5,10)$ and otherwise take $(0,0)$. Use $\lambda\in\{\lfloor d/4\rfloor,\lfloor3d/4\rfloor\}$ with the usual reciprocal charges. This comparison is strict for all 13 two-deletion rows.

## Results

The schedules contain 1,739 five-below inputs with one repeat and 2,735 distinct six-below inputs. For the five-below regression $d=13$, $e=h=x=y=39$, the excesses at $c=19,20$ are $+33,+76$ without the penultimate support limit and $-1080,-978$ with it.

| Six-below rows | Count | Largest excess by the original correction | Largest excess by the alternate calculation |
|---|---:|---:|---:|
| $Q=2$ | 13 | −29 | −28 |
| $Q\ge3$ | 200 | −1,891 | −712 |

These figures concern the 213 retained rows only. They do not give a global trace gap. This check uses the crossing and signed-removal estimates of the original proofs. It is an additional numerical test with a different treatment of the final comparisons.

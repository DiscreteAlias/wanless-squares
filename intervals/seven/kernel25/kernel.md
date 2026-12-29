# Euclidean row and kernel audit

Further estimates related to *Wanless-Global*, pp. 5–8. This note gives a sharper row inequality, classifies its equality cases, proves an exact inverse norm, and gives explicit Euclidean local constants. It leaves comparisons against distant competitors open.

## Statement

Let $B$ be the symmetric Euclidean binary matrix on $n$ positions of degree $d$, with $0<d<n$. Put $g=\gcd(n,d)$. Use the prices $\lambda$ from p. 7. For $s\in[0,1]^n$ of mass $d$, let $D(s)=\lambda\cdot s-\|Bs\|_2^2$ and let $p(s)$ be the minimum $\ell^1$ distance to a row of $B$. Then

$$
 D(s)\ \ge\ \frac{g^2}{2}\,p(s).
$$

The ordinary equality $D(s)=0$ occurs exactly at actual rows. The stronger bound also admits ties at positive distance. They are specified below. The adjusted kernel gap of p. 8 is $2g^2$. The reduced symmetric matrix $M$, with multiplicities $w$, satisfies $\|M^{-1}\|_1=2-g/d$, where the norm is the largest absolute column sum.

## Transfers and price bounds

Proceed by induction on side order, then degree. The complete matrix of side $d$ has constant price $d^2$. Direct sums concatenate prices. In a dense step $n=d+r$ with $0<r<d$, let $H$ have degree $r$, prices $\mu$, and $B=J-H$. For $s$ of mass $d$ and $z=\mathbf1-s$, we have $Bs=(d-r)\mathbf1+Hz$. The difference of the squared norms is $(d-r)(d^2+r^2)$, since $\mathbf1^T Hz=r^2$. Hence with

$$
 C=\frac{(d-r)(d^2+r^2)+\sum_j\mu_j}{d},\qquad
 \lambda=C\mathbf1-\mu,
$$

both $D_B(s)=D_H(z)$ and $p_B(s)=p_H(z)$. Equality at actual rows transfers exactly. Summing the previous row equalities gives $r\sum_j\mu_j=\Phi(H)$. Thus

$$
 C=d^2-dr+2r^2-Z/(rd),\qquad Z=nr^3-\Phi(H).
$$

If $u=d\bmod r$, the Euclidean trace recurrence gives $Z=ur^3-F(r,u)$. Thus $0\le Z\le (d-r)r^3$, using the elementary trace bound $F(v,k)\le vk^3$, obtained by bounding each squared overlap by $k$ times the overlap. By induction $\mu_j\le r^2$, so

$$
 \lambda_j \ge d^2-r(d-r)(1+r/d) > 7d^2/12
$$

because $x-x^3\le 2/(3\sqrt3)<5/12$ on $[0,1]$.

In every dense step one also has $\lambda_j\le d^2-g^2$. Indeed

$$
 d^2-\lambda_j=r(d-2r)+\mu_j+Z/(rd).
$$

For $d>2r$, both $r$ and $d-2r$ are positive multiples of $g$. When $d=2r$, $H$ is a sum of complete blocks, with $\mu_j=r^2=g^2$. For $r<d<2r$ put $u=d-r$. Now $H$ has a complete block and a dense residual of side $r+u$. The previous lower bound on prices gives $\mu_j\ge r^2-ru+u^3/r$ on both parts. Moreover $Z\ge ur^3-ru^3$, since $F(r,u)\le ru^3$. Therefore

$$
 d^2-\lambda_j\ge u^3/r+u(r-u)
     =u^2+u(r-u)^2/r\ge g^2.
$$

This proves the required price bounds through dense and direct sum steps. The margin $g^2$ applies only to the dense residual. Complete blocks have price $d^2$.

## The sharp fractional row inequality

For a sum of complete blocks let $k_i$ be the selected mass in block $i$, with $M_0=\max_i k_i$. Then $g=d$ and

$$
 D(s)=d\sum_i k_i(d-k_i)\ge d^2(d-M_0)=g^2p(s)/2.
$$

Equality holds exactly when all positive $k_i$ are equal. The allocation within each block can be arbitrary subject to the box constraints.

For a mixed sum, write the residual as $B_R$ of side $d+r$, $0<r<d$. Let $s_R$ have mass $h$, and denote the complete block masses by $k_i$ of sum $k=d-h$, with maximum $M_0$. Here $g\le d/2$. The complete block slack alone is at least $dkh+dk(k-M_0)$. If $h\le 2d/3$, the triangle inequality on columns gives $\|B_Rs_R\|^2\le dh^2$. Thus

$$
 D(s)\ge dh(19d/12-2h)+dk(k-M_0)
 \ge d^2h/4+d^2(k-M_0)/3
 \ge g^2(d-M_0)\ge g^2p(s)/2.
$$

The estimate is strict when $h>0$ because of the strict price lower bound. When $h=0$, equality requires $M_0=d$.

If $h>2d/3$, extend $s_R$ deterministically by

$$
 U=\frac{k}{d+r-h}(\mathbf1-s_R).
$$

Then $s_R+U$ is feasible of mass $d$, and

$$
 2\langle B_Rs_R,B_RU\rangle
 =\frac{2k(d^2h-\|B_Rs_R\|^2)}{d+r-h}
 \ge \frac{2k^2dh}{d+r-h}\ge dk^2.
$$

Use $\lambda_R\cdot U\le k(d^2-g^2)$. The complete block contribution $dkh$ together with the displayed cross term cancels $kd^2$. Hence

$$
 D(s)\ge D_R(s_R+U)+g^2k+\|B_RU\|^2
       \ge g^2 p(s)/2.
$$

The last inequality uses $p(s)\le p_R(s_R+U)+2k$, since adding the $k$ units to the residual and removing them from the complete blocks costs $2k$. If $k>0$, the squared norm of $B_RU$ is strictly positive. If $k=0$, a residual row is at least as close as any complete block row, whose distance is $2d$. Thus the residual distance and slack transfer unchanged.

Every positive-distance tie arises from the final sum of at least two complete blocks of side $g$. Assign equal positive masses on any subset of at least two terminal blocks, zero elsewhere, and reverse the recursion by complements and extensions by zero. All such lifts are ties. A two-block split of $g/2$ on each always exists for real inputs, so the coefficient is sharp for each pair. On the grid of denominator $T$, a split among $j$ terminal blocks is possible exactly when $j\mid Tg$. The original row equality $D=0$ has no nonrow ties.

## Inverse and adjusted kernel

Complete blocks reduce to single entries. Positive degree prevents identifications across disjoint summands. Complementation preserves equalities of lines. With $w$ the multiplicities, the smaller-degree reduced matrix $H_0$ in a dense step satisfies $H_0w=r\mathbf1$ and $\sum_i w_i=n$. Direct multiplication gives

$$
 M^{-1}=-H_0^{-1}+\frac{ww^T}{rd},\qquad M=J-H_0.
$$

Inductively $(M^{-1})_{ij}\ge w_iw_j/d^2$ on occupied cells and $(M^{-1})_{ij}\le0$ on empty cells. These signs and bounds hold for the one-entry base and persist across a direct sum. In the dense step they follow from the formula since $1/r^2>1/(rd)>1/d^2$. For each column $j$, the sum over occupied cells of the inverse equals $(MM^{-1})_{jj}=1$ by symmetry, and the full column sum is $w_j/d$. Therefore its absolute sum is $2-w_j/d$. The least multiplicity is $g$, since the Euclidean block sizes end at $g$, giving the norm claimed above.

For $K=BB^TB$ set $R_{ij}=2K_{ij}-\lambda_i-\lambda_j$. In the dense step the cubic kernels sum to $(d^2-dr+r^2)J$, while the prices add to $C$ at each index. Thus $R$ becomes a constant minus the preceding $R$, with occupancy reversed. For a pure complete sum the two values are $0,-2d^2$. At a mixed sum the minimum occupied residual value is at most zero since the occupied average is zero, so adjoining complete blocks cannot reduce this minimum. Within the residual any pair of rows overlaps by at least $d-r$, hence $K_{ij}\ge d(d-r)$ and $R_{ij}\ge -2dr$. The new empty cross values are at most $-2d^2+r(d-r)(1+r/d)$. Their separation from the old minimum is at least

$$
 (d-r)^2(2+r/d)>2g^2.
$$

Thus the new empty cells never tie the old maximum. The residual contains both old extrema, and the exact gap is $2g^2$ by induction. An added complete block ties the minimum exactly when the dense residual has constant occupied adjusted value zero. This happens if and only if the pattern before that dense complement consists purely of complete blocks. In a mixed pattern the previous strict inequality distinguishes empty cross entries from the empty residual maximum. Complementing produces distinct occupied values, of mean zero.

## A fully explicit local estimate

The local proof on p. 6 applies after choosing the best separate row and column permutations. In the original notation let $m=h/t^2$ be edit mass and $\theta$ the midpoint of the gap. Define

$$
 a=8d/g-3,\qquad \tau=\frac{g^2}{16da},\qquad
 b=7+\frac{6d^2+g^2}{\tau^2}.
$$
$$
 \delta=\frac{1}{n^2}\min\!\left\{\frac{g\tau}{4},\frac{g^2}{4ab}\right\},
 \qquad c=\frac{g^2}{8a}.
$$

For $m\le \delta n^2$, the heavy mass on either shore is at most $m/\tau\le g/4$. Assign nearest types to heavy lines and leave light labels unchanged. Each provisional type retains mass at least $g/2$. Let $L$ count light-light edit mass and $P$ integrate nearest distances on all heavy lines, and put $e=L+P+m^2/\tau^2$. The provisional block matrix disagrees with $A$ in mass at most $e$, counting heavy-heavy intersections separately. For its two class-mass vectors $u,v$, summing line errors gives $\|Mv-d\mathbf1\|_1,\|M^T u-d\mathbf1\|_1\le 2e/g$. By the inverse formula, the total surplus across both shores, half the combined absolute deviation from $w$, is at most $2(2-g/d)e/g$.

Move only the surplus lines into deficient classes in units of $1/t$. The result is a relabeling of $W$. Outside moved lines its discrepancy is at most $e$. On their union the discrepancy is at most $2d$ per unit of moved mass, since both $A$ and the rebalanced $W$ are $d$-regular in these weights. Minimality of $m$ gives $m\le ae$.

The seven discarded rectangle terms each contain opposite edited corners, bounding their sum in absolute value by $7m^2$. Also $-2d^2\le R\le 5d^2/6$, hence $\|R-\theta\|_\infty\le3d^2$. The heavy-heavy linear correction costs at most $6d^2m^2/\tau^2$. On light-light cells the linear loss is at least $2g^2 L$. On heavy lines the exact linear and adjacent quadratic combination is $-2D(s)\le -g^2 p(s)$ in the trace change, and the light adjacent quadratics cost at most $4d\tau m$. Consequently

$$
 \Psi(W)-\Psi(A)\ge g^2(L+P)-4d\tau m-(7+6d^2/\tau^2)m^2
 \ge \frac{3g^2m}{4a}-bm^2
 \ge \frac{g^2m}{2a}.
$$

Multiplying by $t^4/4$ proves $C_4(W)-C_4(A)\ge c t^2 h$. These are sufficient constants. The estimates are conservative, particularly the radius. This proves local stability for each fixed Euclidean base pair and all its integer blow-ups. The coefficient $g^2/2$ above is sharp for the single-row estimate. No sharpness of $c,\delta$ is claimed.

There is a limited uniformity in these constants. Put $D_0=d/g$, $\tau_*=\tau/g=1/(16D_0a)$. Then $a=8D_0-3$ and $b=7+(6D_0^2+1)/\tau_*^2$ depend only on $D_0$. Measured relative to $(tg)^2$, both the permitted edit count and the guaranteed loss per edit are therefore uniform over all quotients at fixed reduced denominator $D_0$.

## Exact diagnostics

Run Python 3.10 or later with assertions enabled on check_sharp.py. It constructs the reduced pattern from its ordered leaf sizes and complement parities, then solves the row equalities by rational elimination. It computes the inverse independently of the recursion. The transcript is check_sharp.txt.

All 2,016 pairs of side at most 64 passed the price bounds, inverse sign and norm, and kernel separation checks, representing 4,236,960 expanded entries. The grid checks use class masses since the distance, linear term, and quadratic term all depend only on those masses. The denominators $1,2,3,4$ cover all sides through $28,20,14,12$, respectively. The pair $(27,10)$ is also included for denominators 2 and 3. Over 1,328,922 class vectors, exactly 13,670 gave ties at positive distance in the sharp inequality, all as predicted. At $(27,10)$, the three grids had 1,504, 43,011 and 404,479 vectors, with 0, 6 and 4 positive-distance ties. The original row equality held at exactly eight types on every grid. Grid totals count each denominator separately. The general proof is independent of these checks.

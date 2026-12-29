# A finite comparison by cutting the residual a second time

This argument is offered for review. All comparisons below are on the original finite grid. No optimality at other scales or dual multiplier hypothesis is used. I use notation and earlier results from *Wanless-Seven* (D25) and *Wanless-Path* (P23). The numerical premises are isolated below.

**Claim under the stated premises.** For each integer $q\ge 2$ and $x\in[9/13,7/10]$ with $xd$ integral, a maximizer on $(q+x)d$ vertices per shore with degree $d$ consists of $q-1$ complete components and a connected component which is the bipartite complement of a degree-$xd$ maximizer on $(1+x)d$ vertices per shore. Every such choice is optimal.

## 1. Inputs and the initial cut

Use mass $1/d$ per vertex and integrate over each index, including in matrix products. Write $T(A)=\operatorname{tr}((AA^\top)^2)/d^4$ in terms of the unweighted trace. Write $1+G(x)$ for the largest $T$ of a binary matrix of side mass $1+x$ with all line degrees one. Fix a finite maximizer $A$ and let $\Delta=q+G(x)-T(A)\le0$.

I assume the following inputs, available from the earlier cut, growth, repair and grouping estimates with the indicated numerical certificates.

- The whole-unit cut after $m=q-1$ deletions has crossing mass below $.00055$ per direction. After the D25 p. 5 adjustment the block sizes are $m+p,1+v$ with $p+v=x$, $p\ge0$, $e+.18p\le.00055$, $p\le.001$ and $.691\le v\le.70$. Here $e$ is the external crossing mass per direction. With blocks $B,X,Y,D$ in reading order, let $\alpha,g$ be the degrees of $X$ and $f,\beta$ those of $Y$. Their maxima $a,H,F,b$ satisfy $a+F,b+H\le1$ and $a+b\le .82$ for $p>0$. We use $[G(x)-G(v)]/4\ge .18p$.
- Use the simultaneous ordered and batch repair of $1-D$ from D25 p. 6, with repaired matrix $H_*$ of degree $v$. As in D25 pp. 6–7, $B$ splits into $m$ labels with internal crossing mass $I$, $S=e+I\le.00084$, and $E_{.916}=0$ in (7). Use the adjusted scalar bounds for $.691\le v\le.7$. Retain the repair gap
$$
J_*=[v^4+G(v)-T(H_*)]/4\ge0.
$$
It occurs additively on the right of (6) and (7), because replacing $T(H_*)$ by the optimal value is their only loss at that step. Thus
$$
 \Delta/4\ge .175p-.022e+.104I-21S^2+J_*.
$$
As $21(S+e)<.104$, this gives $J_*\le .022e+21e^2$. If $e=0$ then $p=I=0$ and the result already follows. Otherwise $1/d\le\sqrt e<.024$.
- Put $y=1/v-1\in[3/7,.4472]$ and $g_0(y)=2y^4+3(1-2y)^4$. In normalization by degree $v$, $H_*$ has side $2+y$ and trace at least $2+g_0(y)-.00042$. Indeed $4J_*/v^4<.00042$. The construction gives $G(v)/v^4\ge1+g_0(y)$ on this grid by the Euclidean lower bound at $1+1/y=3+z$, $0<z\le1/3$.

The additional numerical input is that this last lower bound on the trace of the regular $H_*$ forces a unit crop with fewer than $.0025$ holes in this normalization. Two sufficient strict tests are

| Side | Condition | Upper bound |
|---|---|---|
| $2+y$ | regular and $K\le.978$ | $2+g_0(y)-.00042$ |
| $1+y$ | degrees at most one and deficit $s\in[.0025,.022]$ | $1+g_0(y)-.00042-.05s$ |

Indeed, the first forces a crop with hole mass $s<.022$ since kernel entries count masses between unit neighborhoods. Remove the heaviest crop. The loss beyond one is at most $2s^2(1+s)<.05s$ for $s>0$ by V19 (1). The second test gives the claim. Undo the scaling. On this $v$-square the edge mass of $D$ is at most $V_0=.0025v^2+e$, since the repair adds at most $e$ mass of edges to $1-D$.

## 2. A variable cut inside $D$

Choose two sets of common mass $r=v+h$ in $D$, called the $R$ sets, with $0\le h\le .1$, minimizing $V-.52h$ where $V$ is the edge mass between them. Let $L=V-rh$ and $M=e+L_+$. Write $t=1-h$ for the size of the remaining sets, called the $T$ sets, and $u=1-r$. Split
$$
D=\begin{pmatrix}Z&1-P\\1-Q&E\end{pmatrix}.
$$
Use $P,Q$ also for the respective masses of the missing edges. Write $X_0$ for the crossing mass from $B$ into $R$ and $Y_0$ for that from $R$ into $B$.

For an $R$ row let $z$ be its degree in $Z$ and $s$ its degree in $P$. For a $T$ row let $H_T$ be its degree in $Q$. Use primes for the analogous quantities on columns. Let $\phi=f$ on rows and $\phi'=g$ on columns. Then
$$
s=z-h+\phi,\quad E\mathbf1=u+H_T-\phi,\quad
P=L+Y_0,\qquad Q=L+X_0,\qquad |E|=tu+\delta,\quad
\delta=L+X_0+Y_0-e .
$$
Here $|E|$ denotes edge mass. In particular $L\ge-e$, $P,Q,\delta\le M$. By the minimizing choice
$$
 L+(r-.52)h\le V_0,\qquad M\le .002325,\quad h\le.014.
$$
If $L\ge0$, also $M+.171h\le.002325$.

With maxima on the corresponding shores we have
$$
 z_{\max}+(H_T)_{\max}\le r,\quad
 z'_{\max}+(H'_T)_{\max}\le r,\quad
 (H_T)_{\max}+(H'_T)_{\max}\le2r-.52+.024.
$$
The first two are one-shore swaps. For the last, adding a pair raises $V$ by the two degrees into $R$ times $1/d$ plus at most $1/d^2$. The move is allowed since $h+1/d<.1$. If $h>0$, removing a pair gives $z_{\max}+z'_{\max}\le.52+1/d\le.544$.

## 3. Repairing the two small diagonal blocks

For a binary square block on this grid with target degree $k$, let $A_+,A'_+$ be its integral excesses over $k$ on the two shores and $b$ the signed difference of total mass from target. There is a binary repair using at most
$$
D_0=A_++A'_++(-b)_+
$$
deleted edge mass. First transfer from a surplus row to a deficient one through a column witnessing their strict degree difference. Then do the transpose. When $b\ge0$, only surplus lines remain to be repaired. Delete surplus-surplus edges while possible, then use two deletions and one insertion through neutral intermediates as in D25 p. 16. When $b<0$, use the complementary procedure. In particular with only deficiencies, after all direct insertions a deficient column has a neutral nonneighbor, which has some neighbor missed by a chosen deficient row. A delete-and-two-insert step is possible. Each line's deviation from target never increases or changes sign. Counting deletions in each phase gives the displayed bound.

Suppose $A_+,A'_+\le M$, $D_0\le 2M$. The loss in $T/4$ is at most
$$
 k^2D_0+2M^2+k\sqrt{2}\,M^{3/2}.
$$
Use the convex tangent at the pre-edit matrix for each whole edit. The kernel at a deleted edge is at most $k^2+M+k\min(\xi_i,\xi'_j)$ by integrating the current degrees on either neighborhood, where $\xi_i,\xi'_j$ are positive parts of the excesses. Additions help. Each deletion with both endpoints still excessive removes an original edge and such an edge cannot be added again while both endpoints are excessive. The integral of the minimum over those deletions is at most $\sqrt{D_0 A_+A'_+}$ by Cauchy–Schwarz and domination by the initial excesses.

Apply this to $Z$ with target $h$ and $E$ with target $u$. Each has excesses bounded on the two shores by $P,Q$ in some order. The deletion bounds are respectively at most $P+Q+(-L)_+$ and $P+Q+(-\delta)_+$, both at most $2M$. Let $Z_*,E_*$ be the resulting blocks. The total loss in quarter units is at most
$$
 u^2[P+Q+(-\delta)_+]+2h^2M+4M^2+.309\sqrt{2}\,M^{3/2},
$$
since $h+u=1-v$. The new $D_*$ with diagonals $Z_*,E_*$ and both off-diagonals full is regular of degree one on the original grid. In particular $T(D_*)\le1+G(v)$.

## 4. Expansion on $D$

Set $j=(r+t)/2-u$, $c=r(t-2u)$, and let $\epsilon$ be one for $\delta<0$ and zero otherwise. Define
$$
 C_e=2ru-\epsilon u^2,\qquad C_R=c+\epsilon u^2,\qquad
 C_L=2rv-tu+\epsilon u^2 .
$$
For later use put
$$
 Q_R=\tfrac12[\phi^2+s^2+t(z^2-h^2)]-u z s-\tfrac u2 s(s-u)_+,\qquad
 Q_T=\tfrac{1+r}{2}\phi^2-(r-u)\phi H_T+jH_T^2 .
$$
The following inequality includes the two half-square costs of the crossings with $B$. All integrals over lines in this section include their transposes when marked by a sum over shores.
$$
 \frac{T(D)-1-G(v)}4 +\tfrac12\sum_{\rm shores}\int_D \phi^2
 \ \le\ -C_e e-C_R(X_0+Y_0)-C_L L
 +\sum_{\rm shores}\left(\int_R Q_R+\int_T Q_T\right)
 +10M^2+3VM+2h^2M+.309\sqrt2\,M^{3/2}.             \tag{1}
$$

Here are details of the expansion. Write $U=1-P$, $W=1-Q$. In addition to the four individual fourth traces divided by four, the terms in $T(D)/4$ are
$$
 \tfrac12(\|Z^\top U\|^2+\|ZW^\top\|^2+\|UE^\top\|^2+\|W^\top E\|^2)
 +\langle Z,UE^\top W\rangle .
$$
In the comparison with $D_*$ all degrees in the repaired diagonal blocks are constant. The terms involving them, apart from their individual fourth traces, depend only on those degrees.

* The change of $T(U)/4$ from the full rectangle is at most
$-rtP+\tfrac r2\int s^2+\tfrac t2\int (H'_T)^2+P^2/2$. In the expansion the negative cubic absorbs the fourth trace of $P$ by bounding one factor by one. Likewise for $W$.
* Bounding $W$ by one in the product with $Z$ costs at most $\tfrac t2\int(z^2-h^2)$ relative to the repaired value, and similarly on the other shore.
* Write $d_i=u+H_{T,i}-\phi_i$ on $T$, and use $d'_k$ for column degrees of $E$. The difference of the $UE^\top$ term from the repaired value is
$$
 ru\delta+\tfrac r2\int(H_T-\phi)^2
 -\int H'_T E^\top d+\tfrac12\int_R\|E\mathbf1_{P_i}\|^2 .
$$
The negative term is at most $-u\int H'_T d'+Pe$. For the last integral put $s=|P_i|$. Each squared norm is at most $us^2+s\int_{P_i}H'_T$ by the bound $E\mathbf1_{P_i}\le s$. Alternatively it is at most $u^2s+u\int_{P_i}H'_T+Qs$ by bounding $E\mathbf1_{P_i}$ by $d$. Use the first for $s\le u$ and the second otherwise. Thus this integral before halving is at most $\int_R[us^2-us(s-u)_+]+P^2+PQ$, extending products to all pairs. Repeat on the other shore.
* In the mixed term the change is at most
$$
 tu L+\delta V-u\int_R zs-u\int_R z's'+2Ve+PQ .
$$
Expand the two full rectangles minus their holes. In the negative terms use $d'\ge u-\phi'$ and its transpose. The error is bounded by extending the product of $z$ and $\phi'$ to all pairs, and the final positive term by $PQ$.

Combine the terms, using $\delta V\le MV$. The errors from these expansions are at most $6M^2+3VM$. Add the diagonal repair estimate of Section 3. The linear terms before its leading cost are
$$
 -(rt+u^2)(P+Q)+2ru\delta+tuL.
$$
Adding $u^2(P+Q-\epsilon\delta)$ gives the three displayed coefficients in (1) with a minus sign. The quadratic line terms give $Q_R,Q_T$ directly, since $r+u=1$.

## 5. Combining the line terms

For $0\le b\le1$ set
$$
 m(b)=b+r\min(v,1-b)-\tfrac u2[\min(v,1-b)+b-h-u].
$$
This function increases and $m(0)\ge.418$. Write $c_0=.155-.081\epsilon$ and $c_1=.630-.081\epsilon$. Define
$$
 w(b)=\max\{\min(c_0+.857 b,c_1-.286(1-b)),\
                 \min(.857 b,.476 b+.120)\}.
$$
Then
$$
 m(b)-C_R\le w(b),\qquad
 \tfrac{1+r}2 b-(r-u)(b-u)_+\le w(b).
$$
In fact the first function is the minimum of two affine functions. At zero the first piece is at most $.155-.081\epsilon$, and at one the second is at most $.630-.081\epsilon$. The respective slopes are at most $.857$ and at least $.286$. To see the endpoint bounds for $\epsilon=0$ use
$m(0)-c=(1-v)/2-h(r-.5)$ and $m(1)-c=1-uv/2-r(t-2u)$, decreasing in $h$ and then at $h=0$ in $v$. For the other bound the first slope is at most $.857$, the second at most $.476$, with intercept $(2r-1)u\le .123$. The sharper second affine bound $.476b+.120$ for $b\ge u$ follows from $(1+r)/2-(2r-1)=1.5(1-r)\le.4635$ and $.003\le .0125u$. For $b\le u$ the bound holds at $u$ by the preceding estimate and persists to the left because the true left slope $(1+r)/2$ exceeds $.476$.

We claim
$$
 \sum_{\rm shores}\left(\int_R Q_R+\int_T Q_T\right)
 \ \le\ C_R(X_0+Y_0)+C_L L-.105 L_+
 +\sum_{\rm shores}\int_D \phi w(\phi)+14M^2+2hM .              \tag{2}
$$
For $T$ rows the part other than $jH_T^2$ is paid immediately since $H_T\ge(\phi-u)_+$. On an $R$ row use $z=h+s-\phi$, $t\le1$ and put $a_*=(z-h)_+$, $b_*=(h-z)_+$. Then
$$
 Q_R\le \phi^2+[r a_*-\tfrac u2(s-u)_+]s+ht(s-\phi).
$$
The right side minus $Q_R$ is $h(s-\phi)^2/2+uhs+rb_*s\ge0$. The last term of the upper bound integrates over both shores to $2htL$. We can use the slightly sharper bound $2htL$ together with $\int b_*\phi$ as follows. Since $s-\phi=z-h$, the discarded term $r[(z-h)-a_*]s$ is $-r b_*s$. We will only need the simpler total estimate $2htL+h(X_0+Y_0)\le2hM$, using $b_*\phi\le h\phi$.

Split each row's mass $s$ in the holes $P$ into three parts. The first part has mass $\phi-b_*$. From the remaining mass $a_*$ take a second part of integral $L_+$, possible since $\int_R a_*=L+\int_R b_*$. The third part then has integral $\int_R b_*-(-L)_+$. The first two parts and the third can be selected fractionally. Use the same construction on the other shore for $Q$.

At a hole $(i,k)$ in $P$, include the column charge $jH'_{T,k}$. The first part has row charge
$$
 q_i=\phi_i+r a_{*,i}-\tfrac u2(s_i-u)_+
$$
because $\phi^2=\phi(\phi-b_*)+\phi b_*$. Here $0\le q_i\le m(\phi_i)$ by $a_*\le\min(v,1-\phi)$ and $s\ge a_*+\phi-h$. Also $jH'_T\le .564\cdot.714<m(0)$. Pair these two charges at $m(\phi_i)$ by $a+b\le m+ab/m$ for $0\le a,b\le m$. On the third part bound the row charge by $r a_*$, keeping the negative subtraction if needed to cap it at $m(0)$. More precisely use $\max(0,r a_*-\tfrac u2(s-u)_+)\le m(0)$ since $s\ge a_*$. Pair at $m(0)$. Thus, apart from products, the first and third parts cost at most
$$
 \int_R\phi m(\phi)-m(0)(-L)_+
$$
per shore. Both product terms combined cost at most
$$
 \frac{.564}{.418}(Y_0+P)P
$$
on this orientation, by $q_i\le\phi_i+s_i$ and $a_*\le s$. For $Q$ use the transpose.


On the second parts we show a combined cost at most $.54L_+$ plus product errors. If $L\le0$ these parts are absent.

* When $h>0$ use caps $\max(.12,r z_{\max},j(H'_T)_{\max})$ on $P$ and the transpose on $Q$. Their sum is at most $.54$ by Section 2. In particular two hole terms cost at most $.564(2\cdot .714-.52+.024)$, a mixed choice costs at most $.714^2$, and a floor with a non-floor costs at most $.12+\max(.714\cdot.544,.564\cdot.714)$. Pair at the stated caps. Product errors total at most $.714\cdot.564(P^2+Q^2)/.12$, using $a_*\le s$. Together with the previous products this costs below $14M^2$.
* When $h=0$ the second parts have exactly the marginals $z,z'$ of $Z$. Couple each $Z$ edge to a second-part $P$ hole on its row and a second-part $Q$ hole on its column. Use conditional independent sampling, ignoring zero marginals. Write $a=r z_i$, $b=r z'_k$, and $c,d$ for the $jH'_T,jH_T$ terms on those respective holes. Thus $a+d,b+c\le .54$ by the one-shore swaps, $c+d\le .54$ by joint addition, and $c,d\le .39$. Then
$$
 a+b+c+d\le .54+(ab+ac+bd)/.15.
$$
Indeed the product numerator is $(a+d)(b+c)-cd$. Subtract $.15(a+b+c+d-.54)$ and check the four corners of $a+d\in[d,.54]$, $b+c\in[c,.54]$. Integration costs at most $[.49L^2+.385(P^2+Q^2)]/.15$ beyond the linear charge, by extending products on $Z,P,Q$ to all pairs. Including first and third parts this is below $14M^2$.

For $L\ge0$ use $C_L\ge.645$ and for $L<0$ use $C_L\le .814<2m(0)$. This proves (2).

## 6. Return to the original cut

Since $V\le L_++rh\le M+.714h$, the total errors in (1) and (2) are at most
$$
 M[27M+4.15h+2h^2+.309\sqrt{2M}]<.096M.
$$
If $L\ge0$ use $M+.171h\le.002325$, and otherwise $M=e\le.00055$, $h\le.014$. Combining gives
$$
 \frac{T(D)-1-G(v)}4+\tfrac12\sum_{\rm shores}\int_D \phi^2
 \le -C_e e-.105L_+ +\sum_{\rm shores}\int_D \phi w(\phi)+.096M . \tag{3}
$$

For clarity, the original crossing estimate before the $D$ repair is
$$
 [T(A)-T(B)-T(D)]/4
 \le e^2+\int_X[A_0(\alpha)+g/2]+\int_Y[A_0(\beta)+f/2],
\quad A_0(b)=[b-v(b-v)_+]/2 .
$$
This follows from P23 p. 10 by dropping the favorable product. The two terms $g/2,f/2$ integrate on crossing edges to the half-squares already included in (3). Use the same $B$-diagonal estimate as in P23 (9) and D25 (6). Write $R_i,R'_k$ as on D25 p. 7. We obtain
$$
\begin{aligned}
\Delta/4\ge {}&(.18-p^2/4-1.09S)p+(1+C_e)e+I+.105L_+-.096M\\
 &-\int R_i-\int R'_k-\sum_{\rm shores}\int_D\phi w(\phi)
   -.65S^2-.5 I^2-e^2 .
\end{aligned}                                                    \tag{4}
$$

Here are explicit constants for the pairing argument of D25 p. 12. Put $\widetilde w=w-c_0$. It is nonnegative, increasing in the weak sense, and bounded by $.857 b$ at $b$ since $w(0)=c_0$. Use $\rho=.92$ and the following caps.

| $\epsilon$ | $c_0$ | $\widetilde w(1)$ upper bound | floor $\eta$ | $\gamma$ | $\gamma+2c_0$ |
|---|---:|---:|---:|---:|---:|
|0|.155|.475|.021|.960|1.270|
|1|.074|.522|.068|1.052|1.200|

Use the shifted $A_*$ of D25 p. 7 with this $\rho$. We have $A_*(b)\le b$, $A_*(.82)\le .80$ and
$$
 A_*(b)+\max(\eta,\widetilde w(1-b))\le\gamma .
$$
The rational checker verifies this by monotone envelopes on 4,000 intervals. Thus no excess term occurs. To recall the pairing details, set $u_1=\max(\eta,\widetilde w(F))$, $u_2=\max(\eta,\widetilde w(H))$. These are caps on the shifted exterior charges on $Y,X$ respectively and sum to at most $\gamma$.

If $p>0$, the exterior charges on $X,Y$ can be capped at two numbers in $[\gamma-.80,.80]$ summing to $\gamma$. Indeed $a+b\le.82$ and the mixed caps are valid by the swaps. Pair as on D25 p. 12, with internal cap $\rho$, to obtain total cost $\gamma e+\rho I$ plus at most
$$
 [ .857(1/(\gamma-.80)+1/.80)+1/\rho ]S^2
$$
after subtracting $2c_0e$.

If $p=0$, take the line caps $A_r=\gamma-u_1,A_c=\gamma-u_2$ and the residual coefficient $c_*=\gamma-u_1-u_2\in[0,\rho]$. For an original large row write $l_i$ for its internal crossing degree, $d_i=\alpha_i+l_i$, $s_i=\min(1,\alpha_i/A_r+l_i/\rho)$, and transpose for columns. As on D25 p. 12 the capped row total is bounded by $(A_r\alpha_i+\rho l_i)s_i$ by Cauchy–Schwarz and its bound by $d_i^2$. Interpolate $\widetilde w(g)$ using $u_2(1-s_i)+.857g s_i$ and transpose. Put $J=\int s_i$, $J'=\int s'_k$. Apart from the baseline $2c_0e$, this bounds the total by
$$
 (\gamma-c_*)e +.857e(J+J')
 + c_*[S+2.1 S^2+1.01S(J+J')+JJ']
 +(\rho-c_*)[I+JJ'].
$$
Here the bound on the summed deficits uses the original labels' holes as on D25 p. 12. The denominators $\min(A_r,\rho),\min(A_c,\rho)$ are at least $.48$, so $J,J'\le S/.48$ and $c_*(J+J')\le2S$. Hence in either case the four subtracted line and explicit quadratic terms of (4) cost at most
$$
 (\gamma+2c_0)e+.92 I+15 S^2 .
$$
Finally $1+C_e\ge1.408$ or $1.326$ respectively. Therefore
$$
 \Delta/4\ge .175p+.030e+.08I+.009L_+-15 S^2 .
$$
Since $S=e+I\le.00084$, this is strictly positive if $e>0$. That contradicts finite optimality. The zero case in Section 1 gives exact separation. Each label is regular inside its own shores, hence has mass at least one on each. The total forces equality, so the labels are complete. The residual has size below two and is connected by regularity. Complementation fixes its full optimization problem, giving the claimed formula and all ties.

## Checks and limits

Run the companion scalar script with Python 3 and compare the output to its transcript. The finite proof uses both extra crop tests, the indicated older prefix and growth tests, and the common repair and grouping lemmas as mathematical premises. The script checks the scalar steps in this argument, not those mathematical premises.

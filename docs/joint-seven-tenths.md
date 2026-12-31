# A joint repair at seven tenths

[Two earlier prices](repair-thirds.md) · [Marked insertions, pp. 10–13](Wanless-Five-Sevenths.pdf#page=10) · [Scalar replay](../checks/joint_seven_tenths.py)

**Lemma for review.** Use a finite grid of mass $\lambda=1/d$ per vertex, integrating over every repeated index. Let $D$ be binary on matched shores of mass $m=1+v$, degrees at most one, with shortages $f,g$, $c=\int f=\int g$, $W=\int f^2+\int g^2$. Put $Q=J-D$. Write $1+G(v)$ for the maximum regular degree-one fourth trace $T$ on this grid and side. For either of the following rows, and for [the six rows of A](#5-extension-down-to-665), we have
$$
\begin{aligned}
 [T(Q)-v^4-G(v)]/4&\le (2v^2-\sigma)c+2.09c^2+\int_Q fg-.065W,\\
 [T(D)-1-G(v)]/4&\le -(1-v-v^2+\sigma)c+2.59c^2+[(1-v)/2-.065]W. \tag{1}
\end{aligned}
$$

| Row | Range of $v$ | $c\le\eta$ | $\sigma$ | $\tau$ | $L_0$ | $L_1$ |
|---|---:|---:|---:|---:|---:|---:|
| B | $[.691,.7]$ | .00055 | .110 | .010 | .024 | .020 |
| C | $[.698,5/7]$ | .001 | .170 | .010 | .032 | .023 |

The second line follows by the [complement identity](repair-thirds.md). At $v=.7$ the two prices (2) and (4) of that note give mixed margins $1+L-v-\omega(1-v)$ of $-71/1700$ and $(1-3\sqrt7)/200$ on substituting in their formulas. The margin is affine, so averaging cannot make it positive. In row C we have $L=1-v-v^2+\sigma=-.02$ and $\omega=1-v/2-.065=.585$, giving **.1045**. The earlier marked insertion proof already gave the .17 linear saving at this point. Here the same edits also pay for the decrease in $W$. The lemma by itself does not force the small cut.

## 1. Split the repair when the restricted choices end

We give the calculation for $.665\le v\le5/7$, $\sigma\le.17$. The numerical conditions below are checked row by row. Assume $c>0$, so $\lambda^2\le c$. Delete all possible edges joining excessive lines of $Q$, one at a time. Write $U$ for the result, $F,G_c$ for its excesses over $v$, $b$ for each integral, $W'$ for the new sum of squares. Use a **single** tangent at $Q$. At initial excesses $x,y$ the price $K_Q=(QQ^\top Q)_{ij}$ is at most $v^2+c+v\min(x,y)$, by summing degrees. We have
$$
 v^2+xy-v\min(x,y)\ge\sigma+.13(x+y).
$$
For $x\ge y$ take $x=y$ by completing the square or $x=1$ with $y=0,1$ by affinity. The decrease of $W$ is at most twice the integral of $f+g$ on the deleted set. Thus
$$
 [T(Q)-T(U)]/4\le (2v^2+c-\sigma)(c-b)+\int_Q fg-.065(W-W').
$$

Now choose excessive $i,j$ and neutral intermediates $k\in N(j),l\in N(i)$ with $kl$ absent. Erase $il,kj$, insert $kl$. Such a switch exists by degree comparison. In $U$ the excessive sets span an empty rectangle. Inductively no intermediate can belong to either original excessive set, since its opposite endpoint still belongs to the other set. Thus the erased edges were in $U$, insertions persist and the neighborhoods of excessive lines shrink.

Use a switch with both intermediates of previous inserted degree strictly below $\tau$ whenever **any** excessive pair allows it. Write $r$ for the total inserted mass of these restricted switches, $h=b-r$, and $L=\max(2\tau,\lambda)$. The restricted load on each line is at most $L$, since a line can be used only once when $\lambda\ge\tau$. At exhaustion freeze as heavy the lines of load at least $\tau$. Their mass on each shore is at most $a=c/\tau<v$.

For every remaining excessive pair the rectangle on the light parts of its two neighborhoods is full. Each light neighbor is neutral, so both excesses are at most $a$. Thus the remaining square sum $W''$ satisfies
$$
 W''\le 2ah. \tag{2}
$$
Fullness persists. During the remaining switches always use a light $k\in N(j)$ and a missed $l\in N(i)$. Then $|N(i)\cup N(k)|\le v+a$. On the current tangent the two deletion rectangles intersect only inside the insertion rectangle. The net loss per unit is at most the edge mass on $(N(l)\cup N(j))\times(N(i)\cup N(k))$, at most $v(v+a)+b$. Relative to $2v^2+2b$ this saves at least $v(v-a)$.

## 2. The Gram remainder through a partial repair

Let $B=U+V$ be the matrix at exhaustion. On the tangent at $U$ each erased edge costs at most $v^2+b$ by initial neutrality at one end. Keep the credit $K_U(k,l)$ on each insertion. In addition, with $H=BB^\top-UU^\top$,
$$
 T(B)-T(U)-4\langle K_U,V\rangle=2\|U^\top V\|_F^2+\|H\|_F^2.
$$
This identity justifies all upper tangent bounds on losses. Write $F'',G''$ for the residual excesses and $\Delta F=F-F''$, $\Delta G=G_c-G''$. Then
$$
 H\mathbf1=-v\Delta F-U\Delta G+VG''\le-v\Delta F,
$$
because all edits on columns still excessive were erasures. Complete the square against $-v(\Delta F_i+\Delta F_j)/m$ to get
$$
 \|H\|_F^2\ge(2v^2/m)\int(\Delta F)^2-2(v/m)^2r^2.
$$
On any column with positive $\Delta G$, the column integral of $U^\top V$ is $-v\Delta G$ by initial neutrality of the erased rows. Cauchy–Schwarz gives $\|U^\top V\|_F^2\ge(v^2/m)\int(\Delta G)^2$. Using $(x-y)^2\ge x^2/2-y^2$, the extra saving in quarter trace is at least
$$
 \delta(W'/2-W'')-\tfrac12(v/m)^2r^2,\qquad .13\le\delta=v^2/(2m)\le.15 .
$$
By (2) this pays $.065W'$ at cost at most $.30ah$ and the displayed quadratic term. The total quadratic cost is bounded by $c(c-b)+2b^2+(v/m)^2r^2/2\le2.09c^2$.

Let $Q_*$ be the final regular square and $\Delta=[v^4+G(v)-T(Q_*)]/4\ge0$. It remains to show
$$
 \Delta+\int_{\rm restricted} K_U+[v(v-a)-.30a]h\ge\sigma(r+h). \tag{3}
$$
If $\Delta\ge\sigma c$ this follows immediately.

## 3. A cut chosen after repair

Assume $\Delta<\sigma c$. Divide vertex masses by $v$ in $Q_*$. This gives degree one and side $2+y$, $y=1/v-1$, with shortfall $4\Delta/v^4$ from the optimum. Use a matched cut of sizes $1+p,1+s$ with $p+s=y$ and crossing mass $t$ in each direction. Denote the two crossing blocks by $X,Y$, in reading order, the shortages on the first diagonal by $\alpha,\beta$ and on the second by $f',g'$. Put
$$
 A_s(z)=z-s(z-s)_+/2,\quad w=1-s/2,\quad
 \mathcal R=\int_X[A_s(\alpha)+wg']+\int_Y[A_s(\beta)+wf'] .
$$
Comparing with the union of the two separately repaired diagonals, [Five Sevenths, (2), (3) and (5)](Wanless-Five-Sevenths.pdf#page=9) give
$$
 \Delta/v^4\ge(2-y-y^2+2ps)t-4t^2-\mathcal R. \tag{4}
$$
We need the following data for a **single** cut, including $\Delta/v^4\ge\mu t,\ t<T_0,\ A_s(1)\le M,\ w\le w_0$.

| Row | $y\le Y_0$ | $4\Delta/v^4<$ | $T_0$ | $\mu$ | $M$ | $w_0$ |
|---|---:|---:|---:|---:|---:|---:|
| B | .4472 | .0011 | .001 | .427 | .89 | .83 |
| C | .433 | .0029 | .0018 | .454 | .89 | .83 |

* B uses [Uniform, pp. 3, 9–10](Wanless-Uniform.pdf#page=9). The `dense` and `crop` comparisons give a unit missing less than .0045. The trace excess lost in removing a unit missing $u<.022$ is at most $1.75u^2<.05u$ for $u>0$ by [the hole estimate](hole-slope.md). At zero it is zero. Minimizing $t+.11p$ nearby gives $s>.419$ and $\Delta/v^4\ge(.452-25t)t$. The earlier .101 coefficient enters in bounding the shortfall and excluding $.001\le t\le.0045$. Both checks still hold with .110 since $4(.110)\eta/.691^4<.0011$ and the concave lower bound exceeds $.0011/4$ at both endpoints.
* C uses [Five Sevenths, pp. 11–12](Wanless-Five-Sevenths.pdf#page=11) directly. The `deep` comparison gives a unit missing less than .031. The same minimization gives $s>.34$ and the two estimates $(.439-13t)t$ and $(.489-19t)t$. They imply the stated bounds. Here $\lambda\le\sqrt c<.032$.

In both applications the initial unit is in the normalized repaired graph. The distance constraint in the cited arguments permits the one-line moves there. The only sampling inputs to these two stability steps are [dense and crop](../intervals/uniform/) and [deep](../intervals/five-sevenths/).

## 4. Paying for restricted insertions

In original units each matched block has size at most $v(1+y)=1$. Write $B_{\rm off}=2v^2t$ for the total mass between blocks. By $\mu v^2>\sigma$, we have $B_{\rm off}<2c$. Let $D_1$ be the mass of restricted insertions between blocks, $R=B_{\rm off}-D_1$. These insertions persist. If $t>0$, then $v^2t\ge\lambda^2$, whence $\Delta>\sigma\lambda^2$ and $c\ge2\lambda^2$ by integrality. Thus $L\le L_1$ in this case, and always $L\le L_0$.

Let $l,u$ be the row's lower and upper bounds for $v$. We claim
$$
 \Delta\ge\sigma D_1+2u L_1 R. \tag{5}
$$
This is immediate for $t=0$. Otherwise mark the $D_1$ insertions in the normalized cut. Each marked degree is at most $L_1/v$. Their contribution to $\mathcal R$ is at most $2(1+w_0)L_1t/v$ by integrating the four endpoint charges separately. For unmarked edges the two charges on each are bounded by $M$. Use $x+z\le M+xz/M$ and integrate the product over all pairs to get at most $M(2t-D_1/v^2)+2t^2$, since $w\le M$. Thus with $z=D_1/(v^2t)$,
$$
 \Delta/(v^4t)\ge\max(\mu,Mz-\psi),\quad
 \psi=2M-(2-Y_0-Y_0^2)+6T_0+2(1+w_0)L_1/l.
$$
At $0,2$ and the crossing of the two lines, $l^2\max(\mu,Mz-\psi)\ge\sigma z+2uL_1(2-z)$. This proves (5).

On a within-block restricted insertion $kl$ let $c_k,c'_l$ be the off-block degrees **in $U$**. Intersect $N_U(k)$ with each own-block neighbor row of $l$ inside the matched block. There are $v-c'_l$ such rows in mass. Each overlap is at least $2v-1-c_k$ minus the neighbor's off-block degree. The total off-block mass in $U$ is at most $B_{\rm off}+2c$ by counting all later erasures. As $2v-1\le v$,
$$
 K_U(k,l)\ge v(2v-1)-v(c_k+c'_l)-(B_{\rm off}+2c).
$$
On row $k$ the initial off-block edges either survive outside the marked set or are erased. Hence $c_k\le R_k+L+h_k$, where $R_k$ counts the final unmarked crossings there and $h_k$ the unrestricted insertions there. Indeed this row was neutral in $U$, so each erasure has a matching insertion on it. The same holds on columns. Integrate over the within-block insertions of line load at most $L$, dropping nonnegative kernel values on the others. This gives
$$
 \int_{\rm restricted}K_U\ge [l(2l-1)-2uL_0-4\eta]\,(r-D_1)-2uL_1 R-2uL_0 h .
$$
The coefficient of $r-D_1$ is at least $\sigma$, as is $l(l-\eta/\tau)-.30\eta/\tau-2uL_0$. Adding (5) proves (3), hence (1).

Run `python3 -I -B checks/joint_seven_tenths.py` for the exact scalar inequalities. The earlier orbit tables replay under `make intervals`. These computations check numerical premises of a mathematical proof, with external review pending.

## 5. Extension down to .665

The following six rows together constitute band A for the parent argument. In each, (1) holds with $\eta=.0021,\ \tau=.013,\ L_0=.046,\ L_1=.033$.

| Lower endpoint $l$ | Upper endpoint $u$ | $\sigma$ |
|---:|---:|---:|
| .665 | .670 | .064 |
| .670 | .675 | .076 |
| .675 | .680 | .088 |
| .680 | .685 | .100 |
| .685 | .690 | .112 |
| .690 | $9/13$ | .117 |

Only the cut data of Section 3 need a new argument. Set
$$
 Y_0=1/l-1,\quad T_0=.003,\quad \mu=2-Y_0-Y_0^2-.90-13T_0,\qquad M=.90,\quad w_0=.86 .
$$
Under $\Delta<\sigma c$ the normalized graph of Section 3 has $y\in[4/9,.505]$ and $4\Delta/v^4<.006$. Its trace exceeds $2+y^4+\min(y,1-y)^4-.006$ by the subtraction construction. Apply [`whole` or `above`](../intervals/joint-seven/) at $x=y$. Hence a heaviest whole unit has missing mass $u_0<.125$, since an entry with kernel greater than $.875$ gives such a unit.

Delete this unit. The increase of deficiency is $u_0$ by regularity. By [the hole estimate](hole-slope.md) its trace loss beyond one is at most $1.75u_0^2$. If $u_0\ge.016$, the corresponding `child` or `offset` test gives squared-shortage sum greater than $2.11u_0-.016$ on side $1+y$. Sort the shortages on each shore and move the common prefix where their sum exceeds $1.11$ as in [the two-thirds proof](connected-thirds.md#1-a-small-cut-with-a-charge-for-moving-lines). Its mass is at most $2u_0/1.11<y$. If $u_0<.016$, take the unit unchanged. Thus in the **regular** graph a global minimizer satisfies $t+.11p<.016$.

In particular $p<.146$, $.298<s=y-p\le.505$. Write $a,b,F,H$ for the maxima of $\alpha,\beta,f',g'$ at this cut. The usual swaps give $a+F,b+H\le1$, $F+H\le1.11$, and $a+b\le.89$ when $p>0$. Enlarging is possible since $s>0$. Thus $w\le7/9+p/2<.86$ and
$$
 A_s(z)+w(1-z)\le A_s(1)=1-s(1-s)/2<.90 .
$$
We show $\mathcal R\le\gamma t+9t^2$ where $\gamma=.90+.555p$.

* For $p>0$ the caps $\max(A_s(a),wH)$ and $\max(A_s(b),wF)$ sum to at most $\gamma$. Use the two mixed bounds, $a+b\le.89$ and $1.11w\le\gamma$. Each is at most $m_0=.80+.50p$ since $A_y(.89)<.80$ by checking the endpoints and $A_{y-p}(.89)$ grows at rate at most .50 in $p$. Raise them to sum $\gamma$ within $[\gamma-m_0,m_0]$. Pair the charges as in Section 4. The product coefficient is at most $w(1/m_0+1/(\gamma-m_0))<9$, since the two terms are less than 1 and 8.
* If $p=0$, use the unit's holes as in [Five Sevenths, p. 12](Wanless-Five-Sevenths.pdf#page=12). Explicitly put $A=\gamma-wF,B=\gamma-wH$, $k=\gamma-wF-wH\ge0$. Use weights $h_i=\min(1,\alpha_i/A)$ and $h'_j=\min(1,\beta_j/B)$ with integrals $J,J'$. On $X$, $A_s(\alpha_i)\le Ah_i$ by the mixed bound and $wg'_j\le wH(1-h_i)+wg'_jh_i$. Transpose on $Y$. Integrate $h_i+h'_j\le1+h_i h'_j$ over the holes to get $\mathcal R\le\gamma t+kJJ'+wt(J+J')$. Since $AB\ge\gamma k$, $A,B\ge\gamma-w$ and $A+B\ge\gamma$, the product coefficient is at most $1/\gamma+w(1/(\gamma-w)+1/w)<9$ using $w\le7/9$.

Substitute in (4) and use $2s>.555$ to get
$$
 \Delta/v^4\ge (2-Y_0-Y_0^2-.90-13t)t .
$$
At both $.003$ and $.016$ the right side exceeds $\sigma\eta/l^4$ in each row. Concavity forces $t<.003$, giving $\Delta/v^4\ge\mu t$. Sections 1, 2 and 4 now apply with the listed parameters. The [cut checks](../intervals/joint-seven/cut.py) verify these bounds and run the same marking test for all six rows.

## 6. Finite tests for the change of strategy

Run `python3 -I -B intervals/joint-seven/switches.py`. The [three examples](../intervals/joint-seven/switches.py) start at $v=.7$ and use ordinary vertex counts. The Gram credit is the exact restricted tangent remainder in quarter-trace units. The last column compares the final repair with the explicit degree-$7d/10$ construction on side $17d/10$, whose ordinary trace is $4967(d/10)^4$.

| Case | $d$ | Direct, restricted, unrestricted edits | Gram credit | Quarter shortfall |
|---|---:|---|---:|---:|
| Exhaustion | 60 | 0, 2, 1 | $259/2$ | 27,244 |
| Marked | 100 | 9, 1, 0 | $839/4$ | 8,322 |
| Within | 100 | 0, 1, 0 | $359/4$ | 0 |

In the first example a cyclic square supplies two intermediates on each shore. After two restricted switches the remaining excessive pair has 41 light neighbors on each shore. Their rectangle is full. The program checks that no restricted choice remains and then checks the unrestricted step. This exercises (2) with positive residual square sum. In the second example all ten units of excess on one shore start on one row. The final cut has two crossing edges, one marked. In the third, an insertion inside a block recovers the reference construction exactly. These are checks of selected edit paths. The proof of (1) is uniform in the grid.

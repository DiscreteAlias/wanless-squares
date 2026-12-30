# Concentration from one group and the cost of moving lines

[Supplier inequality](supplier-loss.md) · [Descent to smaller degree](cut-descent.md) · [Grouping argument](earlier/Wanless-Bands.pdf#page=7) · [Arithmetic](../checks/concentration.py)

**Results for review.** Give each vertex mass $1/d$ and let $A$ be a degree-one optimizer of side $q+x$ in these units, with integer $q\ge2$ and $0<x<1$. Use whole vertices for cuts. Write $k=q-1$. Take a cut of sizes $k,1+x$ minimizing the crossing mass $c$ in one direction. Write $P$ for the first square.

1. Suppose $1/3\le x\le3/5$ and
   $0<c\le\min(.001,(1-x-x^2)/165)$. Group $P$ as below. On each shore of the second square take the largest shortage **supplied by any single group to any one line**, giving $F_*,H_*$. Then
   $$
   \boxed{F_*+H_*>2-2x^2-330c.} \tag{1}
   $$
   The attaining groups may differ. In particular, if $c\le1/5000$ the sum exceeds $1.214$ throughout this interval. Each maximum then exceeds $.214$.
2. Suppose $.45\le x\le.51$. If **any** cut of sizes $k,1+x$ has $c<.006$, then every such optimizer with this property consists of $k$ complete units and a regular optimum of side $1+x$. In particular a counterexample would need at least $.006d^2$ crossing edges in each direction at every such cut.

The first result tests the distribution of suppliers. The second excludes both dispersed and concentrated supplies in a smaller range by also allowing a change of cut. No upper bound on $q$ occurs.

## 1. Cut notation and the prior trace

Allow cuts with first side $k+p$ and second side $1+v$ where $0\le p\le x$, $p+v=x$. Write $c$ for the current crossing mass. Use $P,X,Y,D,\alpha,\beta,f,g,W,\Lambda$ from the [supplier proof](supplier-loss.md). Put
$$
 L=1-v-v^2,\quad \omega=1-v/2,\quad
 A_1(t)=t-v(t-v)_+/2,\quad C=k+p-T(P).
$$
Let $1+G(v)$ be the degree-one optimum on side $1+v$. Comparing with $k$ complete units and a regular optimizer on side $1+x$, (1) and the repair in Section 3 of that proof give
$$
 C\le p+G(v)-G(x)+4\left[-Lc+2.5c^2+
 \int_X A_0(\alpha)+\int_Y A_0(\beta)+\omega W-\Lambda/2\right]. \tag{2}
$$
Here $A_0(t)=A_1(t)-t/2$ and we dropped the nonpositive product term. We only use $p\le.02$ and $C\le.033$ below.

### Grouping the earlier lines

We use the analytic grouping argument on [pp. 7–9 of Bands](earlier/Wanless-Bands.pdf#page=7). Here are the details needed for both results. For $d\ge3$ there are $k$ paired groups in $P$ with off-diagonal edge mass $I$ satisfying $s=c+I\le C$. Each vertex has at least as many neighbors in its own label as in any other single label of $P$. For $k=1$ take the entire first side, since $T(P)\le |P|$.

For $k\ge2$ select $k-1$ rectangles successively, allowing splits, by [the second selection rule on pp. 17–18 of Third](Wanless-Third.pdf#page=17). For mean side $1+\mu$, put $t=1+\mu$ minus internal mass, $\sigma=\max(t,(3t+\mu)/4)$, $b=t+\max(t,|\mu|)$. Both sides must be at least $1/2$. The local inequality (16) there, at maximum score $Z\le.13$ so far, bounds the trace removed beyond one by
$$
 (1-Z)(\mu+t-w)-(1-5.5Z)b,
$$
where $w$ is the sum of existing shortages on the selected lines. Include edges out of $P$ among these shortages. The edge mass removed is $1+\mu+t-w$ and $0\le w\le2t$. With $h$ labels left, the inherited kernel cap $1-Z$ on the remaining rectangle and summation give
$$
 (1-5.5Z)\sum b\le C-(1-Z)c-(h+p)Z.
$$
Thus $\sum b\le C-c$ since $5.5(C-c)+c<1$. Each remaining shore has mass at least $h+p-\sum b$. At slope $.87$ the local inequality still gives a nonnegative saving, since $|\mu+t-w|\le b$. For $h\ge2$ the remaining trace exceeds $.87$ times its edge mass by at least $.13(h+p)-C+.87c>0$. Pad the two neighborhoods at a kernel entry above $.87$ to unit size to justify the next score below $.13$. This proves the induction from the empty prefix.

The intergroup mass is at most $\sum 2t\le\sum b$. Round one shore at a time by integral bipartite flow, maximizing retained edges with label counts between the floor and ceiling of each fractional count. This keeps group sizes at least $1/2$ since they were at least $.967$ and $d\ge3$. Minimize $I$ again subject to these half-unit minima. A shore short of one by $z$ forces mass at least $z/2$ outside the group at its opposite shore. Thus all sizes are at least $1-2s$, permitting single moves and proving the preference assertion.

### Counting the trace of the first square

On its rows let $l_{ij}$ denote the degree into other label $j$, $l_i=\sum_j l_{ij}$ and $d_i=\alpha_i+l_i$. Use primes on columns, with $\beta$ in place of $\alpha$. In a group of sizes $1+a,1+b$ let $\mu=(a+b)/2,\ \ell=(a-b)/2$ and let $t+\ell,t-\ell$ be the integrals of $d_i,d'_j$. Then $\sum t=s$, $\sum\mu=p$. As every opposite group has size at least $1-2s$, the negative offsets on each shore sum to at most $s/(1-2s)$. Thus all sizes are at least $1-s/(1-2s)$. Repeating the argument gives a sum of at most $s/(1-s/(1-2s))\le1.04s$.

We use the diagonal estimate
$$
 T(P)\le k+p^3-4s+2\mathcal D+4[1.10(p+s)s+.5I^2],
 \quad \mathcal D=\int(d_i^2+\textstyle\sum_j l_{ij}^2)+
 \int((d'_i)^2+\textstyle\sum_j(l'_{ij})^2). \tag{3}
$$
Indeed for $U,V$ the two integrals of squared $d_i,d'_i$ in one group, [Third (2)](Wanless-Third.pdf#page=3) gives at most
$$
 1+\mu^3-(2+\mu-t)\ell^2+2t^2-(2-\mu)^2t+(2-a)U+(2-b)V .
$$
Use $4\mu t-aU-bV\le4\mu_+t+2|\ell|t$, absorb the last term against the negative square at cost $.54t^2$, and use $\mu_+\le p+1.04(s-t)$. The latter follows by summing $(-\mu)_+\le1.04t$ over the other groups. The total cube cost is at most $(p+1.04s)^3\le p^3+.23(p+s)s$. Two opposite crossing positions contribute at most $2I^2$. Any remaining nondiagonal walk has adjacent crossings to one common label, with mass at most one available for the fourth line. This gives the remaining terms of (3).

## 2. Charging the lines

There are two choices of charge at an $X$ edge from group $a$ to $z$.
$$
 w_{az}=\omega g_z\quad\text{or}\quad
 w_{az}=[(1-v)g_z+g_{az}]/2 ,
$$
with $g_{az}$ the part supplied by that group. Transpose at $Y$. Set $B=0$ for the first choice and $B=2cI$ for the second. The [supplier bound (2)](supplier-loss.md#2-a-lower-bound-from-the-distribution-among-earlier-blocks) gives
$\omega W-\Lambda/2\le\int_X w+\int_Y w+B$.
Write
$$
 R_i=\alpha_i A_1(\alpha_i)+\sum_j l_{ij}[\alpha_i+(l_i+l_{ij})/2],
 \quad \mathcal R=\int R_i+\int R'_i+\int_X w+\int_Y w.
$$
Inserting (3) in (2) yields
$$
 \frac{G(x)-G(v)-p^3}{4}+(1+L)c+I
 \le\mathcal R+1.10(p+s)s+.5 I^2+2.5c^2+B. \tag{4}
$$

### Integer first side, $p=0$

Let $F=\max f,H=\max g$. For a cut minimizing $c$ at these sizes, swaps give $\max\alpha+F,\max\beta+H\le1$. Let $u,u'$ bound the charges on $Y,X$, respectively. Use the two choices
$$
 (u,u')=(\max(\xi,\omega F),\max(\xi,\omega H))
$$
or
$$
 (u,u')=(\max(\xi,[(1-v)F+F_*]/2),\max(\xi,[(1-v)H+H_*]/2)).
$$
Assume $u+u'\le\gamma$, write $b_0=\gamma-u-u'$ and use $\xi=(\gamma-\rho)/2$ so $0\le b_0\le\rho$. For $1/3\le v\le.60$, $\gamma\ge1$, $\rho=.82$, or for $.43\le v\le.51$, $\gamma=1.03$, $\rho=.8$, set
$$
 A_*(z)=A_1(z)+(z/2+.5-\rho)_+(1-z)/z
$$
with the correction zero at zero. We have $A_*(z)\le z$ and $A_*(z)+\max(\xi,\omega(1-z))\le\gamma$. Indeed the correction is supported above $2\rho-1$ and bounded by $\rho-\sqrt{2\rho-1}$. At $\rho=.82$ multiply $A_*(z)\le z$ by $2z$ and compare $(z-.64)(1-z)$ with $vz(z-v)$ at $v=1/3,.60$ by concavity. At $.60$, use $.60z\ge.384>1-z$, and at $1/3$ use $(.36)^2/4<.64(.64-1/3)/3$. For $\rho=.8$ the correction is below $.007$ on $[.60,.62]$ and below $.026$ thereafter, covered by $v(z-v)/2$. In both cases $A_*$ is increasing with maximum $1-v(1-v)/2$. The sum of $A_1(z)$ and $\omega(1-z)$ is at most this same maximum. These bounds prove the claims.

By preference $l_{ij}\le1-\alpha_i-l_i$, so the internal bracket in $R_i$ is at most $(1+\alpha_i)/2$. Capping it at $\rho$ is paid for by $A_*$. Set $A_r=\gamma-u,A_c=\gamma-u'$ and $\sigma_i=\min(1,\alpha_i/A_r+l_i/\rho)$ with column counterpart $\sigma'_i$. Then
$$
 R_i\le(A_r\alpha_i+\rho l_i)\sigma_i.
$$
Indeed the estimate without $\sigma_i$ follows from the swap bound, while $R_i\le d_i^2$ and Cauchy–Schwarz give the other estimate. On $X$ use $w\le u'(1-\sigma_i)+\omega g_z\sigma_i$, and transpose. Writing $J_r=\int\sigma_i,J_c=\int\sigma'_i$ gives
$$
 \mathcal R\le(\gamma-b_0)c+\omega c(J_r+J_c)
 +b_0\left(\int d_i\sigma_i+\int d'_i\sigma'_i\right)
 +(\rho-b_0)\left(\int l_i\sigma_i+\int l'_i\sigma'_i\right).
$$
Use $\sigma_i+\sigma'_j\le1+\sigma_i\sigma'_j$ on diagonal holes and on internal crossings. Diagonal hole degrees are $d_i+b,d'_j+a$, and removing the offsets costs at most $1.04s(J_r+J_c)$. Total hole mass is $s+\sum ab\le s+2.17s^2$ since $p=0$. The two sets of positions are disjoint. Thus
$$
 \mathcal R\le\gamma c+\rho I+2.17b_0s^2+
 (1.04b_0s+\omega c)(J_r+J_c)+\rho J_rJ_c . \tag{5}
$$

## 3. A necessary concentration at every quotient

Suppose the hypotheses of (1) hold. The elementary inequality $y+z\le M+yz/M$ on $[0,M]$ applied on each crossing at $M=\omega$ gives
$$
 \int_X A_0+\int_Y A_0+\omega W\le 2\omega c+c^2,
$$
since $\int_X\alpha g\le c^2$ and similarly on $Y$. Hence (2) gives $C\le4(1+v^2+3.5c)c<5.5c$. We have $d\ge3$ by integrality of $cd^2$. Group as above.

Use the second choice in Section 2 with $\gamma=1+L-165c\ge1$ and $\rho=.82$. If $u+u'\le\gamma$, then $J_r+J_c\le7.43s$, $J_rJ_c\le(60/7)s^2$. In fact $J_r\le s/\min(A_r,\rho)$, and similarly for columns. The two denominators are at least $1/6$ and if either is clipped at $\rho$ the other is at least $1/6$. Otherwise their sum is at least one, so their product is at least $(1/6)(.70)$ and the reciprocal sum is at most $6+1/.70$. Combining (4) and (5) now gives
$$
 165c^2+.18I\le
 [2.17(.82)+(1.04(.82)+5/6)7.43+.82(60/7)+1.10+.5+2.5+2]s^2
 <30s^2 .
$$
This is impossible since $s<5.5c$ and $165c\le.165$. Thus $u+u'>\gamma$. Neither floor can be active as $\xi+5/6\le\gamma$. Now $F+H\le2$ proves (1).

## 4. Paying for a change of size

For $.45\le x\le.51$ and $0<p\le.02$ on the original grid we claim
$$
 G(x)-G(x-p)>p^3 . \tag{6}
$$
Put $v=x-p$. If $.43\le v<x\le1/2$, use the [one-third theorem](Wanless-Third.pdf#page=1) at degree $j/d=y$ on side $1+y$ for each grid point in $[v,x]$. Its remainder ratio is $1/y-2\le1/3$, with the divisible case immediate. Thus in ordinary counts
$$
 d^4G(y)=2j^4+\mathcal M(d-j,d-2j)-(d-2j)^4.
$$
For a single increment let $n=d-j,h=d-2j\ge2$. Delete two perfect matchings in an optimum at $(n,h)$, at trace cost at most $8nh^2$ by the [matching estimate](deficiency-growth.md#3-a-lower-bound-on-the-cost-of-reducing-the-order). Remove one row and column at cost at most $4h^3$ by the line estimate in the same proof. Restore degree $h-2$ at cost at most $4h^3$ since at most $h$ repairs are needed. Thus the increase divided by $d^3$ is at least
$$
 8y^3-8(1-y)(1-2y)^2-8(1-2y)^3>.50 .
$$
Summation proves (6) here. If $1/2\le v$, use [the order comparison (4)](deficiency-growth.md#3-a-lower-bound-on-the-cost-of-reducing-the-order) with lower offset $v$. Its complete-block premise follows from [the near-one theorem](twenty-two.md) since $(1-y)/y\ge49/51>21/22$ for $1/2<y\le.51$, or by divisibility at $1/2$. This gives a gain of at least $8p^3/3$. If $v<1/2<x$, the spectral bound $G(v)\le v^3$ follows by bounding each nonconstant squared singular value of the complement by $v^2$ and their sum by $v$. Meanwhile $G(x)\ge x^4+(1-x)^4$. Thus the gain is at least $(1/2-v)/4+3(x-1/2)^2>p^3$. Indeed for $a=1/2-v$, $b=x-1/2$ we have $(a+b)^3\le4(a^3+b^3)<a/4+3b^2$ since $a+b\le.02$.

## 5. No small nonzero cut near one half

Given a cut as in the second result, minimize $c+.30p$ over all matched cuts with $0\le p\le x$. Then $p<.02$ and $.43<v\le.51$. Swaps give $\max\alpha+F,\max\beta+H\le1$. Moving a row and column into the first side gives $F+H\le1.30$ and, if $p>0$, shrinking gives $\max\alpha+\max\beta\le.70$. Indeed the possible common edge only decreases the cost of either move. If the starting cut has zero crossings, additivity and the trace cap on the integral side already prove the result. Otherwise $cd^2$ at the starting cut is a positive integer, so $d\ge3$.

Use $\gamma=1.03$. Pair the two charges on each exterior edge at caps $\max(\max\alpha,\omega H)$ and $\max(\max\beta,\omega F)$ when $p>0$. For the preliminary bound at either $p$, replace the first argument in each maximum by half that argument. The sum of the caps is at most $\gamma$ by the move and swap bounds, and each is at most $.785$. Raise them to sum $\gamma$ within $[.245,.785]$. In (2) the product inequality at these caps costs at most
$$
 (.785/2)(1/.245+1/.785)c^2<2.11c^2.
$$
Consequently $C\le p+4(1.03-.2299+4.61c)c\le p+3.32c<.0201$. Group the first side as before.

For $p>0$, use the first charges in (4). The full exterior caps just given cost at most $4.21c^2$ in addition to $\gamma c$. Internal brackets are at most $.85$ by preference, and also bounded by $d_i$. The product inequality on the two ends of an internal crossing costs at most $s^2/.85$ in addition to $.85I$. Thus by (6),
$$
 .1999c+.15 I<
 [1.10(p+s)+.5I+s/.85]s+6.71c^2\le .13s,
$$
a contradiction even at $s=0$.

For $p=0$, use (5) with $\rho=.8$ and the first charges. Here $u+u'\le1.03$ and $s\le3.32c$. Unless $c=0$, put $j=I/c\in[0,2.32]$. As $A_r,A_c\ge.245$ and $A_r+A_c\ge1.03$, the clipped denominators have reciprocal sum at most $1/.245+1/.745<5.43$ and reciprocal product at most $1/(.245\cdot.745)<5.48$. Using $J_r\le c/A_r+I/.8$ and transposing, (4) and (5) would imply
$$
\begin{aligned}
 .1999+.2j&\le .006\big[(2.17(.8)+1.10)(1+j)^2+.5j^2+2.5\\
 &\quad+(.832(1+j)+.785)(5.43+2.5j)+.8(5.48+6.79j+1.563j^2)\big].
\end{aligned}
$$
This fails at both endpoints and hence throughout by convexity of the right side. Therefore $c=p=0$. The integer side achieves trace $k$ by optimality, forcing complete units. This proves the second result.

The [scalar program](../checks/concentration.py) checks the rational endpoint estimates. The arguments use analytic grouping and repair. They do not assume any missing interval witnesses from historical drafts. The [interval proof](half-cut.md) forces the initial small cut throughout the second range.

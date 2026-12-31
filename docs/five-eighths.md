# Complete components through five eighths

[Growth for all increments above one half](upper-growth.md) · [Comparison certificates](../intervals/five-eighths/README.md) · [Earlier assembly](three-fifths.md)

**Computer-assisted theorem for review.** For integers $d>0$, $q\ge2$, $n=qd+r$ and $0<r/d\le5/8$, every simple $d$-regular bipartite four-cycle maximizer on $n$ vertices per shore has exactly $q-1$ components $K_{d,d}$. The remaining component is the bipartite complement of a degree-$r$ maximizer on $d+r$ vertices per shore. Every such choice works. At $r=0$ all $q$ components are complete.

The earlier argument covers $[0,3/5]$. We prove the theorem on $[3/5,5/8]$, including the zero of $1-x-x^2$. In the cut estimate the sign change is absorbed by retaining the two exterior charge bounds separately. No missing historical numerical tables enter this argument.

## 1. Prescribed and variable sizes

Use the [notation of the preceding interval](three-fifths.md#1-finding-a-cut-with-a-small-charge). Each vertex has mass $1/d$, line degrees start at one, and $T$ is fourth trace divided by $d^4$. Put $x=r/d$, $k=q-1$ and
$$
 \ell=x^4+(1-x)^4+(2x-1)^4+(2-3x)^4+(5x-3)^4,\qquad D=x-\ell.
$$
A maximizer has $T\ge q+G(x)\ge q+\ell$ by taking $k$ complete components and the [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x). Its successive shorter lengths from $1,x$ are exactly the five bases displayed above, stopping at zero. In particular $0\le5x-3\le2-3x\le2x-1$. Since $\ell'$ increases to $29/32$,
$$
 D\le459/1024<.45,\qquad D/(3+x)<1/8.
$$

Delete $q-2$ heaviest whole units successively. For current side $N$, deficiency $e$ and largest missing mass $Z$ so far (initially zero), the [prefix argument](hole-slope.md#extension-through-one-eighth) gives
$$
 e\le D,\qquad Z\le1/8,\qquad K\le1-Z,\qquad
 T\ge N-D-\tfrac74\min(Ze,e^2).
$$
Indeed the argument uses $D/(3+x)<1/8$ before these deletions, $N\ge1+x>(11/4)D$ even after the next one, and $2D<1$ in the comparison of consecutive deficiencies. The assertion includes the empty prefix for $q=2$.

On side $2+x$, the missing mass of the next heaviest unit must be below $1/8$. Otherwise padding neighborhoods gives $K\le1-1/8$, and [`top`](../intervals/five-eighths/README.md#parent) contradicts the trace lower bound using $Z\le1/8$. Perform this deletion too. The same prefix inequalities now hold on side $1+x$.

* Use `broad` with $z=Z$ and the cost $7Ze/4$. This gives $e<.08$.
* Use `middle`, `tail` and `fixed` with $z=0$ and the cost $7e^2/4$. This gives **$e<.005$ at the prescribed sizes**, for every choice of heaviest units.
* Write $W$ for the integral of squared shortages over both surviving shores. If $e\ge.0045$, `move` implies $W>2.25e-.0045$.

Among cuts with $k+p,1+v$ rows and columns on the respective sides, $p+v=x$, $p,v\ge0$, let $c$ be the crossing mass in one direction (equal to that in the other). We obtain
$$
 \boxed{\min(c+p/4)<.0045.} \tag{1}
$$
Indeed the original deleted union gives $p=0,c=e$. Otherwise repeat [the sorted move](three-fifths.md#1-finding-a-cut-with-a-small-charge). For each of the two separately decreasing lists $f,g$ of exterior shortages we have $\int f^2\le\int_0^e f$ and its counterpart, since $\int f=e$ and $(\mathbf1_{[0,e]}-f)(f-f(e))\ge0$. Move the common prefix where $f+g>1.25$. These are whole lines of mass at most $2e/1.25<x$. Thus
$$
 c+p/4\le e-\int(f+g-1.25)_+\le2.25e-W<.0045.
$$

## 2. Pricing the exterior edges

At a minimizing cut $p<.018$, $.582<v\le.625$. Unless $c=p=0$, integrality gives $d\ge3$. For $p>0$ the [growth theorem](upper-growth.md) gives $G(x)-G(v)>p^3$. For $p=0$ the difference is zero. Use the [cut estimates (2)–(5)](concentration.md#1-cut-notation-and-the-prior-trace) with the first choice of charges, so $B=0$ there. Put
$$
 L=1-v-v^2\ge-1/64,\quad \omega=1-v/2<.71,\quad
 A_1(t)=t-v(t-v)_+/2,\quad A_0(t)=A_1(t)-t/2 .
$$
Write $a,b$ for the largest row and column shortages in the first square $P$ and $F,H$ for those in the second. As in the [swap calculation](three-fifths.md#2-charges-at-a-minimizing-cut),
$$
 a+F,\ b+H\le1,\quad F+H\le1.25,\quad a+b\le.75\text{ if }p>0.
$$

Use $\gamma=.90$. In the preliminary estimate cap the two charges at each crossing edge by the common bound for its orientation
$$
 \max(A_0(a),\omega H),\qquad\max(A_0(b),\omega F).
$$
For the final estimate at $p>0$ replace $A_0$ by $A_1$. In both cases the two caps sum to at most $\gamma$. Indeed $A_0(1)<.383$, $A_1(t)\le t$, $1.25\omega<.90$, and mixed choices use $A_1(t)+\omega(1-t)\le1-v(1-v)/2<.883$. Each cap is at most $.73$ since even $A_1(.75)\le.75-.625(.75-.625)/2<.73$. Raise the caps to sum $\gamma$ within $[.17,.73]$. For $0\le z,z'\le M$ use $z+z'\le M+zz'/M$. The products on each orientation integrate to at most $\omega c^2/2$ preliminarily and $\omega c^2$ finally by dropping the crossing indicator. The combined product error coefficients are at most $5.15/2$ and $5.15$ because $.71(1/.17+1/.73)<5.15$.

Equation (2) of the cited cut estimates gives
$$
 C=k+p-T(P)\le p+4(.90+1/64+5.075c)c\le p+3.76c<.018 .
$$
[Group the first side](concentration.md#grouping-the-earlier-lines) into $k$ paired labels with internal crossing mass $I$ and $s=c+I\le C$. Each line prefers its own label to any other single label.

**If $p>0$**, the two ends of an internal crossing have brackets at most $(1+.75)/2=.875$ by preference. Each bracket is also bounded by the total outgoing degree of that line. Apply the same product inequality, with aggregate error at most $s^2/.875$. Using the full exterior charge and strict growth in (4) of the cut estimates gives
$$
 .084375c+.125I<
 [1.10(p+s)+.5I+s/.875]s+7.65c^2 .
$$
Since $s\le p+3.76c$ and $c,I\le s$, the right side is at most
$$
 [1.10p+(1.60+1/.875)(p+3.76c)+7.65c]s
 \le18.1(c+p/4)s\le.08145s.
$$
This contradicts the strict inequality, also when $s=0$.

## 3. When the first side is integral

Now $v=x$ and $\omega\le.70$. Use the [integer-side estimate (5)](concentration.md#integer-first-side-p0) with $\rho=.87$, $\xi=(\gamma-\rho)/2=.015$. Set
$$
 u=\max(\xi,\omega F),\quad u'=\max(\xi,\omega H),\quad
 b_0=\gamma-u-u',\quad A_r=\gamma-u,\quad A_c=\gamma-u'.
$$
Here $0\le b_0\le\rho$ by $F+H\le1.25$ and the floors. To verify the pointwise charge condition, the correction in $A_*$ of that proof is supported above $.74$ and bounded by $\rho-\sqrt{.74}<.01$. On the support $(t-.74)(1-t)\le vt(t-v)$ since $.60(.74)>.26$. Hence $A_*\le t$. Also
$$
 A_*(t)+\max(\xi,\omega(1-t))\le .883+\max(.015,.01)<.90.
$$
For the constant branch use that $A_*$ is increasing with maximum $A_*(1)=1-v(1-v)/2$. Above $.74$ its derivative is $(1-v)/2+.37/t^2$. For the other branch add the correction to the mixed bound in Section 2. These are exactly the charge and sign conditions used in the derivation of (5).

Assume $c>0$ and put $j=I/c$. The following table retains the actual coefficient $b_0$ of the diagonal holes. Use upper bounds $B_0$ on $b_0$, $S$ on $1/A_r+1/A_c$, $P_0$ on $1/(A_r A_c)$ and $J$ on $j$.

| Range of $b_0$ | $B_0$ | $S$ | $P_0$ | $J$ |
|---|---:|---:|---:|---:|
| $[0,.30]$ | .30 | 6.43 | 7.15 | 2.76 |
| $[.30,.52]$ | .52 | 4.31 | 3.59 | 2.76 |
| $[.52,.87]$ | .87 | 3.00 | 2.12 | 2.22 |

For an interval starting at $h$, both denominators are at least $m=\max(.20,h+\xi)$, and their sum is at least $.90+h$. The two reciprocal bounds follow by taking $m,.90+h-m$. Normally $j\le2.76$ by the estimate for $C$. In the last range $u+u'\le.38$ and **both** preliminary caps are at most $.383$. Thus
$$
 C\le4(.766+1/64+4.33c)c<3.22c
$$
by the product estimate with $.70/.383+2.5<4.33$. This gives the last entry.

The integrals in (5) satisfy $J_r\le c/A_r+I/\rho$ and its transpose. Substitute the resulting bounds on their sum and product into (4) and (5) there. This requires
$$
\begin{aligned}
 .084375+.13j\le .0045\big[&
 (2.17 B_0+1.10)(1+j)^2+.5j^2+2.5\\
 &+(1.04B_0(1+j)+.70)(S+2j/\rho)\\
 &+\rho(P_0+Sj/\rho+j^2/\rho^2)\big].
\end{aligned}
$$
In every row the left exceeds the right by more than $.007$ at $0$ and $J$. Convexity of the right side excludes every intermediate $j$. Consequently $p=c=0$.

## 4. Equality and checks

Trace is additive at the zero cut. On the integral side it is at most $k$, with equality precisely for complete units by the zero-or-one row overlap criterion. The other side has trace at most $1+G(x)$ and cannot split since its side is below two. Both bounds are simultaneously attainable. Complementation on this second side proves the stated characterization in both directions, as well as
$$
 \mathcal M(qd+r,d)=qd^4-r^4+\mathcal M(d+r,r).
$$
Here $\mathcal M$ is maximum ordinary fourth trace. A subsequent use of the recurrence still needs its own ratio check.

Run `make five-eighths`. See the [arithmetic](../intervals/five-eighths/cut.py), [exact comparison layout](../intervals/five-eighths/README.md) and [review of the previous inputs](three-fifths-review.md). These checks accompany an analytic proof. Only degree six has been formalized in Lean. Full disconnection remains open.

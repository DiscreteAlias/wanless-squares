# A smaller removal cost from the distribution of holes

[Removal expansion](quarter-removal.md) · [Previous price](half-cut.md#2-a-signed-estimate-for-removal) · [Exact scalar check](../intervals/coupled/slope.py)

**Lemma for review.** Give vertices mass $1/d$ and let $M$ be a binary matrix with line degrees at most one, with at least $d$ lines on each shore. Delete the lines of a heaviest whole $d$ by $d$ square. Write $t$ for its missing mass, $h$ for the signed increase in deficiency (edge mass removed minus one), and $E$ for the fourth trace removed beyond one, in units of $d^4$. Then
$$
 0\le t\le .108\quad\Longrightarrow\quad
 E\le 1.70\,t h,\qquad E\le 2(1-t)h.
$$
All decimals are exact. The second estimate is from [quarter removal](quarter-removal.md). In particular all deletions with $t\le Z\le.108$ admit the common price $1.70 Z$ even if individual increments have either sign.

## Averaging across the holes

Write the four blocks as $B,X,Y,A$ in reading order and $H=J-B$. Use the notation of the [crossing expansion](quarter-removal.md#1-reduction-to-a-scalar-problem). At a hole let $a,b$ be its row and column degrees in $H$, and $ar,bs$ the degrees on those lines in $X,Y$. Thus $0\le r,s\le1$ and $h=\int_H(r+s-1)$. Use $m_b=\max(t,b)$ and $c(a)=1$ up to $1/2$, $1-a$ above. Set
$$
 R(a,b)=
 \begin{cases}
 \min\{1-a-(1-5a/2)(1-m_b)-ab,\ 1/2-a/4\}
      &a\le2/5,\ b\le1/2,\\
 1-a-(1-3a/2)_+(1-m_b)&\text{otherwise}.
 \end{cases}
$$
As in that expansion,
$$
\begin{aligned}
 E&\le2(1-t)h-\int_H L,\\
 L&=2(1-a)(1-b)+2ab-\min(t,ab)\\
  &\quad +2r c(a)[R(a,b)-2t+sab]+2s c(b)[R(b,a)-2t+rab].
\end{aligned}
$$

Here are details of the changed crossing term. At each edge in $X$ let $g$ be its column degree there. Average over the holes in the same row. A swap gives $g\le1-m_b$ for every hole. Before retaining any common-neighbor slack the quantity used for $R$ is $1-a-(1-3a/2)g$. Use this directly except that in columns with $g\ge1/2$ we keep **all** the integrated slack on the rows with $a\le2/5$.

Indeed at fixed column the mean hole degree among all its neighbors is at least the mean among those neighbors with $a\le2/5$. In the [fixed-column expansion](one-below.md#2-the-first-deletion) this gives a saving at least the integral over those neighbors of $ag-\int_{H_i} b$, where $H_i$ is the row of holes. As $c(a)=1$ there, this adds $a(g-b)$ inside the hole average. These columns have $b\le1/2$ throughout. The improved expression is decreasing in $g$ up to the weak endpoint $a=2/5$, so use $g=1-m_b$. When $g<1/2$ the direct expression for those rows is at least $1/2-a/4$. Taking the smaller bound and then transposing proves the claim. The averaging was over a whole column before converting back to rows.

## A term with known integral

For $t>0$ the function $\phi=t(2-t/a-t/b)$ on holes satisfies
$$
 \int_H\phi=t^2(2-|\{i:a_i>0\}|-|\{j:b_j>0\}|)\ge0.
$$
Each support has mass at most one. We prove
$$
 L\ge(2-3.70t)(r+s-1)+\tfrac{11}{40}\phi .
$$
This is the step where a scalar test can use the distribution of the missing mass. Integrating proves the new price. At $t=0$ the removed square is isolated.

For completeness, the following finite rational certificate specifies the scalar proof. Separate affinity reduces to ratio corners. At $(0,0)$ the left side is nonnegative and the right side is negative since $\phi\le2t$. Up to exchange it remains to take $r=1$, $s=0,1$.

1. Multiply the difference by $ab>0$. Put $t=27w/250$. Map $u,v$ affinely onto each pair of intervals with endpoints $0,t,2/5,1/2,2/3,1$. Use both expressions for each active minimum in $R$, requiring the inequality for every choice. Shared endpoints are covered by the adjacent piece that defines the value.
2. For the subtracted minimum $\min(t,ab)$ it suffices to use either $t$ or $ab$. For each resulting polynomial, replace each power $u^j$ by $\binom{i}{j}/\binom{n}{j}$ at index $i$, where $n$ is the degree in $u$. Do the same independently in $v,w$. This gives its tensor Bernstein coefficients.
3. Accept a box when either polynomial has all coefficients nonnegative. Otherwise subdivide at the midpoint by repeated averaging of adjacent coefficients, cycling through $u,v,w$. This preserves coverage. The check terminates with **118 accepted patches**.

Run `make hole-slope` with the replay dependencies. No sampling weights, fitted constants from a run, or numerical tolerances enter this certificate. A separate comparison is needed to force a small cut from the lower deletion cost.

## Extension through one eighth

The same hypotheses give a second pair of bounds
$$
 0\le t\le 1/8\quad\Longrightarrow\quad
 E\le \tfrac74 t h,\qquad E\le 2(1-t)h .
$$
In the scalar proof replace $27w/250$ by $w/8$ and $3.70$ by $3.75$, leaving $11/40$ fixed. At the omitted corner the right side is at most $-2+4.30t<0$. The second run of `make hole-slope` checks **101 patches**. For a separate interpolation check of both rates at degrees $(3,3,5)$, including all four ratio corners, run `python3 -I -B checks/cut_audit/slope_alt.py` with NumPy.

**Application to the next interval.** Let $q\ge2$, $.51\le x=r/d\le.60$ and start at a regular maximizer on side $q+x$. Put
$$
 \ell=x^4+(1-x)^4+2(2x-1)^4,\qquad D=x-\ell .
$$
The [subtraction construction](coupled-cuts.md#1-forcing-a-nearly-complete-unit-on-side-2x) gives $T\ge q+\ell$. Indeed after the first two terms the lengths are $1-x,2x-1$ with $1-x\ge2(2x-1)$. We have $D\le.4416$ and $D/(3+x)<1/8$, by evaluating $D$ and $D-(3+x)/8$ at $.60$ since $\ell'$ increases to $.736$.

Delete $q-2$ successive heaviest whole units. For each prefix let $Z$ be the maximum missing mass so far (initially zero), $S$ the trace removed beyond one per step in total, and $e$ the current deficiency. Then
$$
 Z\le1/8,\quad S\le\tfrac74 Ze,\quad S\le\tfrac74e^2,\quad e\le D,\quad K\le1-Z .
$$
Indeed before a deletion at side $N\ge3+x$ we have by induction
$N-D-\tfrac74Ze\le T\le(1-t)(N-e)$, so $t\le D/N$ since $1-\tfrac74Z>D/N$. Reprice every increment at $\tfrac74$ times the new maximum, using the second bound for negative changes. Telescope and retain the kernel cap under restriction. On the resulting side $N'$ this gives $(1-\tfrac{11}4 Z)e\le D-N'Z$ and hence $e\le D$ since even $1+x>\tfrac{11}4D$. For consecutive deficiencies $b,c$, the sum of old shortages on removed lines is $t-(c-b)\le2b$. On increases use $t\le b+c$ and on decreases use $2(1-t)\ge1.75\ge1.75(b+c)$. Either way $E\le\tfrac74(c^2-b^2)$, giving the quadratic bound.

All these prefix conclusions extend to one more deletion **if** its missing mass is at most $1/8$. The prefix argument alone does not force this last condition or prove disconnection.

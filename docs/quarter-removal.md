# Removing a unit with at most one quarter missing

[Application one below a multiple](one-below.md) · [Original estimate for one eighth](earlier/Wanless-Peeling.pdf#page=3)

**Removal lemma for review.** Give vertices mass $1/d$ and take a binary matrix $M$ with line degrees at most one in these units and at least $d$ lines on each shore. Delete a heaviest $d$ by $d$ block with its lines. Use the notation of [the application](one-below.md#1-target-and-normalization), with $t$ the missing mass in this block, $h$ the signed increase in missing degree, and $E$ the loss in normalized fourth trace beyond one. For $0\le t\le1/4$,

$$\boxed{E\le(2+4t)t h,\qquad E\le2(1-t)h.}$$

This extends the analytic estimate on pp. 3–5 of Peeling. The change is the weight used for high lines. The argument is included to specify all signs when the residual matrix is subregular.

## 1. Reduction to a scalar problem

Write $M$ in blocks $B,X,Y,A$ in reading order, $H=J-B$ and $a_i,b_j$ for the degrees of $H$. Let $a_i r_i$ be the row degrees of $X$ and $b_j s_j$ the column degrees of $Y$, using zero ratios for zero denominators. Then $0\le r_i,s_j\le1$ and $h=\int_H(r+s-1)$. At a hole write $a,b,r,s$ for the corresponding values. Define

$$m_b=\max(t,b),\qquad
c(a)=\begin{cases}1&a\le1/2,\\(1+t)(1-a)&a>1/2,\end{cases}$$

$$R(a,b)=\begin{cases}
a+(1-2a)m_b-ab/2 & a\le1/2,\\
1-a-(1-3a/2)_+(1-m_b) & a>1/2 .
\end{cases}$$

Here $x_+=\max(0,x)$. We use the crossing expansion from [Section 2 of the application](one-below.md#2-the-first-deletion). For $J_X=(MM^\top M)_X-XX^\top X/2$ we have the cap $J_X\le1-t$ by padding neighborhoods. At a crossing edge in row $i$ and column $z$ with column degree $g$ in $X$, we also have

$$J_X\le a_i+(1-3a_i/2)g+t-\int_{j\in H_i}s_j b_j.$$

This uses the same four terms as in the application, with $|Y|\le t$ and degree caps in place of equalities. A swap gives $g\le1-\max_j b_j\le1-m_b$ for every $b$.

Use the second bound with weight $c(a)$ and the cap with the remaining weight. For low rows retain half the integrated slack from $BB^\top X$ as in the application. Explicitly, the slack on low crossing edges integrates to at least $\int_{X,\ a\le1/2}ag-\int_{H,\ a\le1/2}rab$. This follows from the fixed-column average and summing the subtracted term over the $ar$ crossing neighbors in that row. After retaining half, $1-a-g+2ag=a+(1-2a)(1-g)$ gives the low expression for $R$. For high rows maximize the affine term directly over $0\le g\le1-m_b$. Thus

$$(1-t)|X|-\int_X J_X\ \ge\ \int_H rc(a)[R(a,b)-2t+sab].$$

Use the transpose for $Y$. In the expansion of $T(B)$ use $T(H)\le\int_H\min(t,ab)$ by bounding a three-walk both by total mass and by the endpoint rectangle. Collecting terms gives $E\le2(1-t)h-\int_H L$, where

$$
\begin{aligned}
L={}&2(1-a)(1-b)+2ab-\min(t,ab)\\
&+2rc(a)[R(a,b)-2t+sab]+2sc(b)[R(b,a)-2t+rab].
\end{aligned}
$$

## 2. The scalar bounds

It suffices that $L\ge0$ and $L\ge(2-4t-4t^2)(r+s-1)$. Each difference is affine separately in $r,s$, so take endpoint values. Put $C=1+t$. The base term is at least $2(1-a)(1-b)+ab$.

**Neither or just one ratio equal to one.** At $(0,0)$ the claim is immediate. At $(1,0)$ for $a\le1/2$, use $m_b\ge b$ to obtain $L\ge2-2ab-4t\ge1-4t$. For $1/2<a\le2/3$ the base term is at least $1-a$, and $R(a,b)\ge a/2\ge1/4$. Thus $L\ge(1-a)[1+2C(1/4-2t)]\ge0$. For $a\ge2/3$ the base term is at least $2(1-a)$, giving $L\ge(1-a)(2-4Ct)\ge0$. Transpose for $(0,1)$.

**Both ratios one, both degrees low.** Substitution gives

$$L\ge 2-8t+5ab+2(1-2a)m_b+2(1-2b)m_a.$$

Above $a=t$ the right side has derivative $2+b-4m_b\ge0$, and similarly in $b$. On $[0,t]^2$ its corner values are $2-4t$ minus $0,4t^2,4t^2,3t^2$, respectively. Separate affinity proves the bound.

**Both ratios one, mixed degrees.** Take $a\le1/2<b$. Using $m_b=b$ gives

$$L\ge2-4t+2C(1-b)[R(b,a)+ab-2t].$$

For $b\ge2/3$ we have $R(b,a)=1-b$, and completing the square bounds the last term below by $-2Ct^2\ge-4t^2$. Otherwise $R(b,a)\ge b/2+(1-3b/2)t\ge(1+t)/4$. The last term is at least $\min(0,C(1-7t)/4)\ge-4t^2$, using $16t^2+(1+t)(1-7t)=(1-3t)^2$.

**Both ratios one, both degrees high.** Put $u=1-a,v=1-b$. Since $R(a,b)\ge(1-a)b$, we have $R(a,b)+ab\ge b$. Apply both orientations and use $\min(t,ab)\le t$. This gives

$$L\ge2-t-(2t+4t^2)(u+v)-4tuv\ge2-4t-4t^2,$$

where $u+v\le1$ and $uv\le1/4$. The latter target is nonnegative throughout the range. This proves both inequalities.

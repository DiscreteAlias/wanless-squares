# A second estimate for the same repair

Give each vertex mass $\lambda=1/d$. For $v>0$ with $vd$ integral, let $H$ be binary of side mass $1+v$, with row and column degrees $v+\xi_i,v+\zeta_j$, where the excesses are nonnegative. Write
$$
 e=\int\xi=\int\zeta,\qquad L_H=\int H_{ij}\xi_i\zeta_j\,di\,dj,\qquad
 P=\int \xi^2+\int\zeta^2,
$$
$$
 B(t)=\frac{v^2t^2}{2(v+t)},\qquad \Phi(\xi,\zeta)=\int B(\xi)+\int B(\zeta).
$$
Use normalized products and the rectangular trace $T(M)=\|MM^{\mathsf T}\|_F^2$.

**Lemma.** Delete edges joining two excessive lines until none remain. Then make any sequence of legal alternating moves to regularity, including the sequence from the chosen-path proof. Denote the total excess after direct deletions by $b$ and the final matrix by $H_*$. Then
$$
 \frac{T(H)-T(H_*)}{4}
 \le 2v^2e+\frac{e^2+b^2}{2}+L_H-\Phi(\xi,\zeta).                  \tag{1}
$$
In particular the quadratic term is at most $e^2$. The complementary block satisfies
$$
 \frac{T(J-H_*)-T(J-H)}4
 \ge (1-v-v^2)e-\frac{1-v}{2}P-e^2-\frac{b^2}{2}+\Phi(\xi,\zeta).
                                                                        \tag{2}
$$

## Direct deletions

Write $K_M=MM^{\mathsf T}M$, so the directional derivative of $T/4$ at $M$ is $\langle K_M,\cdot\rangle$. Interpolate each deletion linearly. If the current excesses of its endpoints are $f,g$ and total excess is $a$, then
$$
 K_M(i,j)\le v^2+a+v\min(f,g)
 \le 2v^2+a+fg-B'(f)-B'(g).                                        \tag{3}
$$
Indeed the first bound follows by replacing either outer factor by one and using the remaining degree sums. For the second,
$B'(t)=v^2[1-v^2/(v+t)^2]/2$. Suppose $f\le g$. It suffices to show
$$
 f(v-g)\le\frac{v^4}{2}\left(\frac1{(v+f)^2}+\frac1{(v+g)^2}\right).
$$
For $g\ge v$ the left side is nonpositive. Otherwise it is at most $g(v-g)\le v^2/4$, and the right side is at least $v^2/4$.

Let $H_0$ be the matrix after direct deletions, with excesses $F,G$. Integrate (3) per unit mass removed. Each edge was present in $H$ and is deleted at most once, with $fg\le\xi_i\zeta_j$, so the integrated product is at most $L_H$. The derivatives integrate to the drop in $\Phi$ because a fractional deletion of size $d\theta$ lowers each endpoint degree by $\lambda\,d\theta$ and removes mass $\lambda^2d\theta$. Thus
$$
 \frac{T(H)-T(H_0)}4\le
 2v^2(e-b)+\frac{e^2-b^2}{2}+L_H-\Phi(\xi,\zeta)+\Phi(F,G).          \tag{4}
$$

## Indirect moves

At $H_0$ every neighbor of an excessive line is neutral. A legal move chooses an excessive row $i$ and column $j$, deletes $i\ell,kj$ and inserts $k\ell$ at a zero. Such a move exists whenever excess remains. Choose a neighbor $k$ of $j$ and then a neighbor $\ell$ of $i$ missed by $k$, using $\deg(i)>v=\deg(k)$. Both $k,\ell$ are neutral and remain so. Excesses only decrease. No edge can ever join an initially excessive row to an initially excessive column while either remains excessive, because insertions join neutral lines only. Consequently even after becoming neutral, an initially excessive line cannot serve as an intermediate line, since that would require a neighbor still excessive. Thus every initially excessive line undergoes deletions only, and all insertions are between initially neutral lines.

Interpolate the whole indirect stage at once by $M=H_\theta=(1-\theta)H_0+\theta H_*$, for $0\le\theta\le1$. Degrees at this point are $v+(1-\theta)F$ and $v+(1-\theta)G$. For $F_i=h>0$ let $I$ be the original neighborhood of row $i$ in $H_0$, and $S\subset I$ the deleted positions. Then $|I|=v+h$, $|S|=h$ and $M_{i\bullet}=\mathbf1_I-\theta\mathbf1_S$. For each row $u$ set
$$
 x_u=\int_I M_{uw}\,dw,\qquad y_u=\int_S M_{uw}\,dw.
$$
All columns in $I$ stay neutral. Hence
$$
 \int x=v(v+h),\qquad \int y=vh,\qquad
 0\le y\le \min(h,x),\qquad x_u\le v+(1-\theta)F_u.
$$
Expanding the kernel gives
$$
 \int_S K_M(i,\ell)\,d\ell=\int (xy-\theta y^2)\,du.
$$
Use the identity, with zero quotients interpreted as zero,
$$
 xy-\theta y^2=vy-\theta v\,y^2/x+(x-v)y(1-\theta y/x).
$$
The last term integrates to at most $(1-\theta)bh$. By Cauchy–Schwarz,
$\int y^2/x\ge(\int y)^2/\int x=vh^2/(v+h)$. Thus
$$
 \int_S K_M(i,\ell)\,d\ell
 \le v^2 h-\theta\frac{v^2h^2}{v+h}+(1-\theta)bh .
$$
Integrating over $\theta$ and the initially excessive rows bounds the cost of their deletions by $v^2b-\int B(F)+b^2/2$. The transpose gives $v^2b-\int B(G)+b^2/2$ for the other deletions. Their supports are disjoint and insertions have nonpositive cost since $K_M\ge0$. Adding these estimates to (4) proves (1).

## Complement and combined charges

The complement identity of S17 (6) gives exactly
$$
 \frac{T(J-H_*)-T(J-H)}4
 =(1-v+v^2)e-\frac{1-v}{2}P-\frac{e^2}{2}
 +L_H-\frac{T(H)-T(H_*)}{4}.
$$
Substitution proves (2). The full positive $L_H$ in this identity pays for the direct product in (4).

Where the chosen-path lemma applies, use that sequence and give (1) weight $\tau\in[0,1]$ and the chosen-path bound weight $1-\tau$. The complementary gain is at least
$$
 [1-v-v^2+(1-\tau)\sigma]e-\frac32e^2
 -\int \xi\,c_\tau(\xi)-\int\zeta\,c_\tau(\zeta)
 +\frac{1-\tau}{2}L_H+\frac{\tau}{2}(e^2-b^2),
$$
where $c_\tau(0)=0$ and for $t>0$
$$
 c_\tau(t)=\frac{1-v}{2}t+(1-\tau)\frac{R_C(t)}t-\tau\frac{v^2t}{2(v+t)}.
$$
After the adjacent crossing terms add $t/2$ to each line charge, the function in the absorption calculation is $w_\tau(t)=c_\tau(t)+t/2$. The last summand $-\tau v^2t/[2(v+t)]$ is convex. Concavity of the former charge does not transfer automatically.

# Fourteen comparisons for the joint repair argument

[Sampling law](../../docs/half-cut.md#4-the-exact-comparisons) · [Test order](../quotient-two/README.md#exact-reproduction) · [Removal prices](../../docs/hole-slope.md)

**Exact inequalities for review.** Give a binary matrix side mass $N$ and line degrees at most one. Use integrated products, $e=N-|A|$, kernel $K=AA^\top A\le1-z$ entrywise and $W$ the sum of the integrals of the squared row and column shortages. Each row gives $T(A)<B$ where $B=N-x+\ell-\mathrm{cost}$. The first ten use $2/3\le x\le9/13$ and
$$
 \ell=x^4+2(1-x)^4+3(3x-2)^4 .
$$
The **center** row stops at $x=.689$. For the last four use $x\in[4/9,1/2]$ in `whole` and `child`, $x\in[1/2,.52]$ in `above` and `offset`, with
$$
 \ell=x^4+\min(x,1-x)^4-.006 .
$$
All endpoints are included. Exactly three rows have an extra hypothesis. Require $W/2\le1.115e-.0021/2$ in `move` and $W/2\le1.055e-.016/2$ in `child` and `offset`.

| Row | $N$ | $e$ | $z$ | Cost | Segments | Coefficients | Floor |
|---|---|---|---|---|---:|---:|---:|
| top | $2+x$ | $[0,.45]$ | $1/8$ | $1.75ez$ | 10 | 38,400 | 206313307 |
| broad | $1+x$ | $[.08,.18]$ | $[0,1/8]$ | $1.75ez$ | 5 | 38,400 | 3789178959 |
| midlo | $1+x$ | $[.18,.205]$ | $[0,1/8]$ | $1.75ez$ | 19 | 145,920 | 162092621 |
| midhi | $1+x$ | $[.215,.27]$ | $[0,1/8]$ | $1.75ez$ | 13 | 99,840 | 268155907 |
| left | $1+x$ | $[.205,.215]$ | $[0,.04]$ | $1.75ez$ | 8 | 61,440 | 408045399 |
| right | $1+x$ | $[.205,.215]$ | $[.07,1/8]$ | $1.75ez$ | 20 | 153,600 | 132874169 |
| center | $1+x$ | $[.205,.215]$ | $[.04,.07]$ | $1.70ez$ | 23 | 176,640 | 134622727 |
| middle | $1+x$ | $[.04,.08]$ | 0 | $1.75e^2$ | 4 | 15,360 | 3917582210 |
| tail | $1+x$ | $[.013,.04]$ | 0 | $1.75e^2$ | 3 | 11,520 | 1749968957 |
| move | $1+x$ | $[.0021,.013]$ | 0 | $1.75e^2$ | 28 | 107,520 | 128574502 |
| whole | $2+x$ | 0 | $1/8$ | 0 | 8 | 15,360 | 36230235477 |
| above | $2+x$ | 0 | $1/8$ | 0 | 3 | 5,760 | 9677127404 |
| child | $1+x$ | $[.016,.125]$ | 0 | $1.75e^2$ | 9 | 34,560 | 180350485 |
| offset | $1+x$ | $[.016,.125]$ | 0 | $1.75e^2$ | 8 | 30,720 | 2303587422 |

Use `make joint-comparisons`. [Expansion](expand.py), [interpolation](interpolate.py) and [finite differences](newton.py) each check 935,040 positive coefficients on 161 segments. Each floor is the integer part of $10^{12}$ times the smallest Bernstein coefficient of the cleared orbit mean. [Mutation tests](negative.py) require all three programs to reject each of eight damaged inputs. The programs share witnesses and use three earlier implementations of the orbit counts.

## Why the tests suffice

As in [the preceding comparisons](../connected-thirds/#verification), draw four rows and four columns independently with replacement after a fair transpose. Let $F$ be $N^4$ times the indicator of all ones in the first two rows and columns of the sample. Suppose $T\ge B$. Use the [base tests](../half-cut/tests.json). On the three movement rows add the stated upper bound on $W/2$ minus
$$
 N-2N^2 U_{00}+N^3 U_{00}U_{01},
$$
whose subtracted expression has expectation $W/2$ by conditioning on the first sampled row. Thus the weighted test sum $R$ has nonnegative expectation. The witnesses give strictly positive means of $N^4(B-F-R)$ on all 192 orbits, contradicting $\mathbb E F=T\ge B$.

Read each row's JSON files in filename order as `[knot,[[index,numerator],...]]` with denominator $10^{10}$ and zero for an absent weight. There are 426 degree prices per $(e,z)$ corner, varying $e$ fastest. Next come 102 kernel prices per $e$ endpoint, 26 signed edge prices per $z$ endpoint, six shared rectangle prices and, for movement only, a shared price at index 1088. A fixed parameter has just one endpoint. Among 44,422 nonzero weights, the 1,172 negative ones all multiply zero-mean edge tests.

Replace each quadratic cost by its affine chord over the deficiency interval. This reduces $B$ so the resulting comparison suffices. Interpolate corner weights separately in $e,z$. Every price multiplying an $e$-dependent test is constant in $e$, and likewise for $z$. Thus the residual is separately affine. Between two ratio knots interpolate each weight linearly. After clearing denominators by $N^4$ the degree is at most nine, so positivity of all ten Bernstein coefficients proves the claim on the whole segment. No numerical solver or tolerance enters the verification.

## The part outside the center row

Direct searches for one final-matrix comparison across the entire rectangle stalled near $x=9/13,e=.213,z=.05$. This is a limitation of the attempted certificates. For the application we can use the **preceding** matrix instead. Suppose $x\in[.689,9/13]$, $e\in[.205,.215]$ and $z\in[.04,.07]$ is the greatest missing mass of any of the deleted units. Let $b$ be the deficiency just before the final deletion, on side $2+x$. Suppose the prefix bounds hold there, i.e. $b\le.45$ and
$$
 T\ge 2+\ell(x)-1.70zb .
$$
This last bound uses that every prior hole mass is at most $z\le.108$. The kernel there is at most $1-z$. For an earlier maximum this is inherited. For a maximum on the final unit, pad neighborhoods on the preceding matrix and use that the final unit is heaviest.

The last increase is at most $z$, hence $b\ge .205-z$. Also $b<.32$ since otherwise the singular-value bound gives $T\le2+(x-b)^2$, whereas
$\ell(.689)-1.70(.07)(.45)>(9/13-.32)^2$.
Put $h=9/13-x$. Pad with isolated lines of mass $h$ on each shore, refining the grid by equal replication if needed. The trace and kernel cap persist, while $.02<b+h<.33$. Hence the [Uniform high comparison](../../docs/Wanless-Uniform.pdf#page=3) now gives
$$
 T<2+\ell(9/13)-2.25z(b+h).
$$
This contradicts the prefix bound since
$$
 \ell(9/13)-\ell(x)\le\ell(9/13)-\ell(.689)
 <.55(.04)(.205-.04)\le.55z(.205-z)\le.55zb .
$$
Here $\ell$ increases and the quadratic in $z$ increases through .07. See [the rational checks](prefix.py). The padding argument uses a history of heaviest deletions. It makes no assertion about every deficient matrix on side $1+x$.

## Application

The [interval proof](../../docs/eight-elevenths-range.md) uses these comparisons with the [repair](../../docs/joint-seven-tenths.md). Run `make joint-seven` to include the [remaining scalar checks](cut.py) and [construction tests](endpoint.py). The latter count four-cycles and overlaps in examples. Optimality and the characterization of ties use the proof.

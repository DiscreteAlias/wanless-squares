# Internal review of the five-eighths result and the component bounds

[Five eighths](five-eighths.md) · [Upper-half growth](upper-growth.md) · [Pair theorem](component-pairs.md) · [Companion theorem](mixed-pair.md)

Three fresh internal reviews challenged the [merged proofs](https://github.com/DiscreteAlias/wanless-squares/commit/1f14b7238013f2b421a8759e37c331725ff7ca73). No invalidating error was found. These reviews take cited earlier results as inputs. The analytic proofs remain open to external review.

## Growth and cut

In the growth proof the two exterior endpoints of a three-walk have unchanged neighborhoods when the unit grows. The old rectangle on those neighborhoods has unchanged entries. The original kernel cap of one therefore suffices even though degrees of other lines have increased. Restricting both squares to the outside retains the two stated integrals. The check of the short alternating path gives $1-.05/(13/30)=23/26>.88$. The difference between the two incompatible bounds on the rectangle is $11/225$. The argument for $v\ge5/8$ invokes only the earlier result through $3/5$.

The cut review checked the two signs of $1-v-v^2$, both movement cases, admissibility after rounding the groups and the moment normalization. The finite-difference replay recovered all eight minima on 171 segments. The positive movement gap is at least $117/40000$ and the least of the six integer-side endpoint gaps is $797103/10^8$. The subtraction construction uses a prefix of its lengths. For example at $x=.61$ there is another positive length beyond the displayed five.

## Components

The mixed comparison was independently reconstructed from the JSON on the 192 orbits. It has 322,560 positive coefficients and scaled minimum floor 3,770,171,047. The review checked both nonedge averages, the two conditional deletion prices, both changes of formula, and the final companion gap $57123/800000000$. The reference from the earlier pair theorem to the later strengthening is a statement of subsequent progress. The earlier argument uses neither the mixed comparison nor its trimming estimate.

Here is a second certificate for the gap in [the large-pair comparison (2)](component-pairs.md#3-two-large-components). It uses the triangle with vertices $(a,a),(3/8-a,a),(3/16,3/16)$, $a=1/22$, and integer homogeneous forms in the three barycentric coordinates. For **each** choice of last length $s$ or $1-2s$, find a pair of upper bounds on the two penalties by choosing either $F$ or $1/3$ in each numerator. Either bounds the minimum from above. Subtract $11/10000$ from the gap, clear the positive denominators by multiplying by $90000(2-p)^2(2-q)^2$ and homogenize to degree twelve. The program keeps the third exponent implicit. Strict positivity of all 91 coefficients proves the desired inequality throughout the triangle. Otherwise join the edge midpoints, checking all four children. This covers the whole triangle in 25 leaves, with maximum depth eight.

Run `make component-pairs five-eighths mixed-pair`. The [triangle check](../checks/component_triangle.py) and the earlier rectangle check share the analytic inequality and use different enclosures. The finite tests do not establish the applicability of the earlier theorems.

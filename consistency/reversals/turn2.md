# A four-site test at the other turn

[An independent enumeration also gives a linear exclusion on three sites.](audit/four/README.md)

The [crossing proof](outside.md) uses the implication $V\ge-4000\Rightarrow p\sum_i p_i\le0.2332$ at a five-child row with incoming symbol 1. Could the same local strategy handle the original turn, symbol 2? There is an obstruction even on the precise geometry reached after the pair $(0,2)$.

**Result.** A positive mixture of conditional radius-two laws on this geometry has
$$
229<V<230,\qquad 0.245697<p\sum_i p_i<0.245698 .
$$
The latter is over 99.4% of the ordinary degree-five upper bound 0.247088. The mixture satisfies all unit-activity interior flips and positive association in staggered coordinates under arbitrary feasible pins. One-site flip odds at the outer shell are between $1/16$ and one whenever unblocked. **Three pins and one query rule it out as a physical law.**

This is an obstruction to improving the coefficient using just these local conditions. It is a single candidate row. It supplies neither a physical parent-child edge nor a stationary law.

A [separate physical construction](holes/witness.md) passes the conditional odds tests and still exceeds the turn-1 bound. It also allows arbitrarily long continuations.

## A necessary physical alternative

Suppose $x$ has just one neighbor $y$ within the observed region. Vacate $y$ and impose other feasible pins at distances at least three from $x$ in the ambient lattice. Write $r_x$ for the conditional odds of occupying $x$ at activity one. If $b$ is the number of additional neighbors of $x$ in the current induced region, then
$$
2^{-b}\le r_x\le(32/33)^b.
$$
To see this, delete $x$. The odds equal the chance of vacancy of all $b$ neighbors, a product of successive conditional vacancy probabilities. No remote pin can remove any of the neighbors, since a neighbor is at distance at least two from each such pin. The pin at $y$ is vacant. Each neighbor in this product has degree at most five after deleting $x$, so its occupancy is between $1/33$ and $1/2$. The bound is uniform in all further holes. For a fixed region the same $b$ works for every remote pin pattern. Physical limits inherit the result by a subsequence with fixed $b$.

In particular, either $r_x=1$ or $r_x\le32/33$. The interval $(32/33,1)$ is forbidden even when $b$ is unknown. This alternative applies at individual states before averaging over different geometries.

## Explicit law

Start with incoming symbol zero and take exit 2. In the new frame the deleted back vertex is $-X$. The three additional missing shell-two sites are $-X-Y,-X+Y,-X+Z$, by the [frame orders](../../mixing/README.md#which-branches-are-impossible). Use all five children and all fourteen visible shell-two sites left by these deletions. The back-axis offset $-2X$ is not in this graph ball. Let $S$ consist of the fourteen visible sites except
$$
(-1,0,-1),\ (0,-1,1),\ (0,0,2),\ (1,-1,0).
$$

Give each independent set $I$ weight
$$
1+369\cdot16^{-|I\cap S|}.
$$
This sums two product weights before normalization. The first uses activity one throughout. The second replaces the activity on $S$ by $1/16$. The coefficient 369 multiplies that entire second weight. A numerical search suggested the field pattern and an integer coefficient was selected for the exact check.

This law belongs to the convex hull obtained by arbitrary blocking of visible outer sites. For the second term, independently leave each site in $S$ free with probability $1/16$. The probability that a given configuration remains available is $16^{-|I\cap S|}$. Summing unnormalized indicators and then normalizing gives a convex combination of the uniform laws after blocking, with the corresponding partition functions included in the mixing weights.

All interior flips have equal branch mass because they do not change $|I\cap S|$. For an unblocked site in $S$ the fixed-configuration flip ratio is $w(k+1)/w(k)$, where $w(k)=1+369\cdot16^{-k}$. It lies strictly between $1/16$ and one. Each site in $S$ has at least four directions outside the observed ball. The coarse one-site range alone does not detect the obstruction.

### Association, including after pins

Use even-site occupation and odd-site vacancy as increasing bits. Allowed configurations obey one order relation per edge, so they are closed under coordinatewise minimum and maximum. The weight factor on $S$ is log-supermodular since $w(k)w(k+2)>w(k+1)^2$ and all sites in $S$ have the same parity. Edge constraints also give log-supermodular factors. Fixing bits preserves this property.

For completeness, replace each forbidden edge factor zero by $\epsilon\in(0,1)$ and work with the resulting positive log-supermodular weight. Association follows by induction on the number of bits. Each slice on fixing the last bit is associated by induction. The ratio of the slice weights for last bit one versus zero is increasing in all remaining bits. By association in the zero slice, reweighting by this ratio increases the expectation of any increasing function. Hence the conditional expectations of two increasing functions are increasing in the last bit. The conditional covariance formula gives nonnegative covariance, with the one-bit case immediate. Let $\epsilon$ decrease to zero for the given feasible pins.

## Exact rejection

Take the shell-two query and its sole visible neighbor
$$
x=(0,-2,0),\qquad y=(0,-1,0).
$$
Vacate $y$ and occupy $(0,1,1)$ and $(1,0,-1)$. Both occupied pins are at ambient distance four from $x$. The [exact count](turn2.py) gives
$$
0.98413<r_x<0.98414.
$$
This lies in the forbidden interval. In fact 28 of the 45 possible pairs at distance four give odds in that interval for this query, with $y$ vacant. The test needs only the probabilities of two cylinder events on four sites.

The count sums over the 33 allowed center and first-shell configurations. Each unforced, unblocked site of field $a$ contributes $1+a$ and each required occupied one contributes $a$. Evaluate the ordinary potential at label $(2,5)$ and the ordered child probabilities in symbol order $(2,0,4,3,1)$. The script also checks $p/(1-p)=\prod_i(1-p_i)$.

Run `python3 -B consistency/reversals/turn2.py` at the repository root. A remaining question is how much the new conditional odds tests reduce the best *physical* coefficient on this row.

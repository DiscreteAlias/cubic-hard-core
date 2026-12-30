# A two-pair test excludes the proposed law at turn (0,2)

The four-site obstruction checks out. Two occupation probabilities on three sites already exclude its candidate law. This test remains valid after averaging over exterior geometries with the observed sites present.

## A linear inequality

Write $P(v,w)$ for joint occupation at unit activity. In the new frame let
$$
q=X,\qquad u=Y+Z,\qquad s=2Z.
$$
Every induced cubic region containing the three sites satisfies
$$
17P(q,u)\ \ge\ 2P(q,s).
$$

Indeed, the common lattice neighbors of $u,s$ are $Z$ and $Y+2Z$. Let $A$ require $q$ occupied and all **present** common neighbors vacant. Both pair events imply $A$. Given $A$, the site $u$ is free since $q$ is three steps away. It has at most four remaining neighbors. Its odds are at least $2^{-4}$, since after deleting $u$ each successive neighbor has vacancy probability at least $1/2$. Thus $P(u\mid A)\ge 1/17$, while $P(s\mid A)\le 1/2$. Multiplying by $P(A)$ proves the inequality. Neither common neighbor needs to be measured. The inequality passes to limits and convex combinations by linearity.

For the candidate law, multiply every weight by $16^{10}$. The total mass is $123085851094297120$. The two pair masses are $903389362257920$ and $9260629928181760$, respectively. Therefore
$$
17P(q,u)-2P(q,s)=-\frac{19772754362368}{769286569339357}<-0.0257.
$$
This excludes the proposed local law. It gives no bound on the optimum physical branching coefficient.

## Independent replay

Run `python3 -B verify_turn2.py` in this directory with Python 3.10 or later. The checker uses the moving-frame orders and the three nonzero coefficients of the ordinary potential at $(2,5)$. It imports no project code and enumerates individual independent sets directly.

* The new axes in old coordinates are $(-Y,X,-Z)$. Recentring the old origin, back vertex and earlier exits $X,-Z$ deletes $-X,-X-Y,-X+Y,-X+Z$. Expanding from the new center leaves five children and fourteen second-shell sites. The induced graph has 37,681 independent sets.
* For $w(k)=1+369\cdot16^{-k}$, averaging the unnormalized indicators obtained by independently retaining marked sites with probability $1/16$ gives the second product weight up to its multiplier. Normalization weights each blocked law by its partition function. All interior flips preserve weight. Unblocked marked-site flip odds lie strictly between $1/16$ and one.
* In even-occupation and odd-vacancy bits each edge forbids $(1,0)$. Replacing that zero by $\epsilon\in(0,1)$ gives a log-supermodular factor. The marked sites are even, so $w(k)w(k+2)>w(k+1)^2$ supplies log-supermodularity of their joint factor. Any fixing of bits preserves it. The finite FKG inequality and $\epsilon\downarrow0$ give association under every feasible pin pattern.
* In symbol order $(2,0,4,3,1)$ the ordered probabilities satisfy $p/(1-p)=\prod_i(1-p_i)$. The checker gives $p\approx0.24305658$, $V\approx229.39246$ and $p\sum_i p_i\approx0.24569703$. For the comparison with $c=0.247088$, put $t=\sum_i p_i/5$. AM–GM bounds the odds by $(1-t)^5$. The maximum of $(5t-c)(1-t)^5$ occurs at $(1+c)/6$ and is below $c$. The candidate exceeds $0.994c$.

## Original pins

For an unblocked query with $d$ free neighbors, occupancy odds are in $[2^{-d},(32/33)^d]$. After deleting the query each successive neighbor has degree at most five, hence occupancy at least $1/33$. Occupied pins at distance at least three cannot remove these neighbors. The same $d$ therefore works before and after these pins in a fixed region and along a subsequence of fixed degree in a physical limit.

For $x=-2Y$, vacating $-Y$ and occupying $Y+Z,X-Z$ gives odds $28177780665133/28632025576144$ in $(32/33,1)$. Exactly 28 of 45 remote pairs fall in this gap. Even omitting the vacancy works for 21 pairs. The unconditioned odds $0.23823\ldots<1/4$ force degree at least three, yet the displayed occupied pair gives odds $0.92543\ldots>(32/33)^3$.

# What averaging can hide, even with the same radius-three neighborhood

At activity one consider the turn $(0,2)$ with just $-2Z$ missing from the seventeen visible **source** second-shell sites. There exist two nested physical regions whose ordered children agree through radius three, including all fourteen visible second-shell sites there. A convex combination of their child laws has

$$
 V=230,\qquad 0.24585<C=p\sum_i p_i<0.24586 .
$$

Both numbers exceed those of the [earlier rejected law](../turn2.md). This combination has the following properties.

* It passes the conditional odds intervals at **every site through radius two**, with the same actual neighbor sets in both components, for any compatible common pinning. In particular all 45 earlier remote-pair comparisons pass.
* It has positive association in staggered coordinates under every feasible pinning. It satisfies all linear constraints valid on both component laws, including the [two-pair inequality](../audit/four/README.md).
* At radius three **one remote occupied site and one neighboring vacancy** put a query in the forbidden odds gap. The test can be implemented with only single and pair moments.
* The construction works with arbitrarily long incoming and outgoing paths, and in a limit with infinite continuation.

This is a counterexample to bounding the coefficient **computed from an averaged law** by 0.24585 under these tests. Neither graph separately has this coefficient. In the finite example the individual values are about 0.22239 and 0.14379. The potential has opposite signs on the two components. One cannot restrict the physical components to $V\ge0$ by testing that inequality only after averaging. The [physical upper bound](README.md) is unaffected. The mixture on the common radius-three neighborhood cannot be the projection of one physical state, even a limit. A [separate check on the smaller projection](audit/README.md) now excludes even the single and pair moments on seven sites through radius two. It treats two pins together and requires the same hidden neighbors in both tests.

## Regions

Use source coordinates. Start with the [one-hole convention](../holes/holes.md), arriving at the origin from $-X$ first. Take the turn to $c=-Y$, deleting the origin and earlier siblings $X,-Z$. For the source second shell keep every visible site except $-2Z$ and omit the back-axis site $-2X$. Write $D$ for the five neighbors of $c$ that remain and $R$ for the other eleven present sites in the source second shell.

* $U$ consists of the thirteen source shell-three sites touching $D$.
* $W$ consists of the 24 other source shell-three sites touching $R\cup\{-2Z\}$.
* $H$ consists of the 25 source shell-four sites touching $U$. Let $T$ be the twelve sites of $H$ selected by the integer 32967745 with the lowest bit first in lexicographic order.
* $L$ consists of all 27 source shell-five sites touching $T$.

Add $U,T$ and $3Y$ to the smaller region. Add $U,T,W,L$ to the larger one. Use all induced edges. In the child, $Y$ and $Z$ survive as later siblings. The visible shell at distance two is $U\cup\{Z\}$. The site $Y$ is on the child's back axis with its intermediate site deleted. It is retained in the count.

Every additional vertex of the larger region has odd source parity and is at least four lattice steps from $c$. In particular the two children have identical induced neighborhoods through radius three. As in the [individual examples](../holes/witness.md) an arbitrarily long straight prefix can be deleted before arrival. Attach the same ray $4Y,5Y,\dots$ to $3Y$ in both regions. The path $c,-Y+Z,Z,Y+Z,Y,2Y,3Y$ followed by this ray has no chords. Ordered deletions along this path cannot remove a later vertex.

## The averaged law

With the common factor from the detached ray divided out, every unnormalized mass in either graph is affine in $r$, the detached odds at $4Y$. The constant term counts the graph before extension. The coefficient of $r$ counts the graph with $3Y$ deleted. Let $Z_+,Z_-$ be the resulting partition functions, $N_+,N_-$ the unnormalized potential sums, with $+$ denoting the smaller graph. Multiply their unnormalized laws by

$$
 s=230 Z_- - N_-,\qquad t=N_+-230 Z_+
$$

and normalize the sum. Both multipliers have positive coefficients. The combination has exactly the stated potential. This is a genuine convex combination with probability weights proportional to $sZ_+,tZ_-$. The weights may depend on the ray length.

After extending configurations of the smaller graph by vacancies, the mixture on the larger graph is uniform hard core reweighted by $t+s\mathbf1_{\{\text{all added sites vacant}\}}$. In staggered bits using occupation on the parity of $c$ and vacancy on the other, all added sites have the same bit convention. The extra factor is log-supermodular. If exactly one configuration has all added sites vacant, the meet has them vacant too. If neither does, each factor on the meet and join is at least $t$. The case of both is equality. The argument for [association under all pins](../turn2.md) now applies. For any vertex within two steps of $c$ the neighbors are identical, so the same number of free neighbors applies in both graphs after common pins. Conditional odds average with weights proportional to the corresponding vacant masses. This preserves both endpoints of the physical odds interval.

## A three-site exclusion one shell farther out

Set
$$
 x=(-3,-1,0),\quad u=(-2,-1,0),\quad y=(3,-1,0).
$$
These have distances $3,2,3$ respectively from $c$ in the child graph. Vacate $u$ and occupy $y$, which is six steps from $x$. In the smaller graph $x$ has no other neighbor. In the larger graph it has four additional neighbors, each a leaf at $x$. Thus if $M_+,M_-$ are the joint masses for $x,y$ occupied, the odds for $x$ in the mixture under these pins are
$$
 \rho=\frac{s M_+ + t M_-}{s M_+ +16t M_-}.
$$
The [integer check](mixture.py) gives $0.9755<\rho<0.9757$ for every extension. Without a ray the fraction is
$$
\frac{25357934094200176440709861423507}{25992026669837111719989240548857}.
$$

In a single physical state, either $x$ has no other neighbors and the odds equal one, or at least one other neighbor remains. Occupying $y$ cannot remove it. After deleting $x$ it has degree at most five, so its vacancy probability is at most $32/33$. The odds are bounded by this vacancy probability. The closed alternative passes to limits, whereas the displayed interval lies strictly inside $(32/33,1)$.

In moments set $a=P(x,y)$ and $b=P(y)-P(u,y)$. The pins have positive mass. Adjacency gives $\rho=a/(b-a)$. Hence the exact alternative is
$$
 2a=b\quad\text{or}\quad 65a\le32b.
$$
The disjunction must be imposed at an individual state. Averaging across the two alternatives may lose it.

## Verification

Run `python3 -B mixture.py` with Python 3.11 or later in this directory. It uses integers and fractions. See the [replay](mixture.log).

Fix the occupied subsets of $R$ and $T$. The unblocked members of the selected $W$, the fifth shell and the later sibling $Y$ have two choices each. Record these multiplicities by the available subset of $U\cup\{Z\}$. Sum over supersets to count each occupied subset of that shell. Given it, the center alone or any retained subset of its five unblocked neighbors gives the star counts. A second summation records the joint occupations of $T$ by counting all available shell subsets before summing over $R$. The two partition totals must agree.

Write $E_i$ for the vacancy counts in the averaged law [as before](README.md), prior to normalization. Each is quadratic in $r$. For the coefficient compare
$$
 E_5\sum_{i=0}^4(E_i-E_{i+1})\prod_{j\ne i,\,0\le j<5} E_j
 \quad\text{with}\quad
 (E_0+E_5)\prod_{j=0}^4 E_j .
$$
All thirteen ratios of corresponding coefficients are strictly between the stated bounds. The odds at the three sites and the earlier 45 tests use analogous degree-two comparisons. Coefficientwise comparison handles all nonnegative $r$ and hence every finite truncation. The bounds have uniform slack, so they persist along convergent subsequences.

For a short independent cross-check run `python3 -B eliminate.py`. The [second program](eliminate.py) builds the 45- and 95-vertex children directly. Each elimination sums the factors containing a chosen site over its two spins. Only edges in the original region forbid simultaneous occupations. It repeats the counts after deleting the ray attachment and checks both endpoint odds and coefficients. The polynomial comparison for all ray lengths remains in the first program.

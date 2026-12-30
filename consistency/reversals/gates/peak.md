# The largest five-child occupation with unbounded continuation

Use unit activity below the first edge. Consider physical limits for which the current rooted component is infinite. Equivalently for the bound, take a sequence of rooted finite induced regions with the size of this component tending to infinity. At a root with five present children the sharp upper bound on its limiting occupation probability is

$$
p_*=\frac{131072+65536\,r_*}{285171+145153\,r_*},
\qquad
r_*=\frac{m_*}{1-m_*},\qquad
m_*=\frac{33-\sqrt{1025}}{32}.
$$

In particular $0.459496728501916<p_*<0.459496728501917$. The [finite two-ball](../../feasibility/ordinary.md#why-this-gives-no-global-contraction) reaches $131072/285171=0.4596259787\ldots$, which is strictly larger. Every five-child state with $p\ge0.4594$ and an infinite continuation has the [one-gate geometry](README.md). At $p_*$ there exists such a continuation with $\Delta_2<-266000$ on an edge that can itself continue indefinitely.

A stationary law samples only states with arbitrarily long paths almost surely. Indeed, sampling the kernel for any number of steps succeeds almost surely by stationarity, and each finite physical path visits distinct vertices. Thus the bound applies even without the zero-score hypothesis.

## Extreme probabilities on a branch

Let $m,M$ be the infimum and supremum of limiting root occupations with at most five neighbors and diverging component size, without a frame restriction. In the graph with the root removed one neighbor must have a component of diverging size along a subsequence. Use such a neighbor first in the odds recursion. The other at most four factors are between $1/2$ and one. The chosen neighbor again has at most five neighbors after deletion. Therefore

$$
m\ge\frac{1-M}{17-M},\qquad M\le\frac{1-m}{2-m}.
$$

Combining gives $m\ge1/(33-16m)$, hence $m\ge m_*$. A straight infinite ray attains the lower bound when four transverse leaves are attached to the initial vertex and every other vertex thereafter. The intervening vertices each have only their straight successor after deletion. There are no edges between the leaves at different locations. The two-step recursion for a decorated vertex is $x\mapsto1/(33-16x)$. Its derivative is at most $16/25^2$ on $[0,1/2]$, so finite truncations converge to $m_*$.

## Reducing the core

Use the core $C$ of the [gate theorem](README.md). Exclude $-2X$ even if present since it has no neighbor in the core. Deleting an odd site weakly increases the occupation probability at the even root. Adding an even site also weakly increases it. This follows by integrating the signed covariance from the [derivative identity](../../physical/response.md#a-derivative-with-no-cancellation) in the site's activity, taking the limit at zero.

If a visible second-shell site is missing, delete all third-shell sites and then restore every other missing even site in the core. In the full core, let $B_F$ count independent sets vacating $F$ in the second shell. The number with occupied root is $A_F=2^{17-|F|}$. The [integer counts](gates.py) give $B_\varnothing=285171$ and $\min_x B_{\{x\}}=145153$. Thus with any missing site $p\le65536/145153<0.452$.

Suppose all seventeen sites are present. There must be a third-shell neighbor of the core for a component of unbounded size. If there are at least two such sites, delete all but two, which only increases $p$. Let their core neighborhoods be $F,F'$. The exterior contributions for their four assignments, relative to both vacant, are $1,\alpha,\beta,\gamma$. Each of $\alpha,\beta$ is at least $1/32$ since the site has at most five neighbors outside the core and one may condition on the other site being vacant. Also $\gamma\ge0$. Set $R(F)=A_F-0.4594B_F$. For every pair the checker finds $R(F),R(F'),R(F\cup F')<0$ and

$$
32 R(\varnothing)+R(F)+R(F')<0.
$$

Thus $R(\varnothing)+\alpha R(F)+\beta R(F')+\gamma R(F\cup F')<0$. This proves $p<0.4594$ uniformly, including in the limit, since the finite list has strict slack and the relative exterior weights are at most one by erasing the two spins.

With just one gate $z$, remove $C$ and take the exterior occupation $q$ at $z$. Its component size still diverges, so any limiting $q$ is at least $m_*$. The probability
$$
p=\frac{A_\varnothing(1-q)+A_F q}{B_\varnothing(1-q)+B_F q}
$$
decreases in $q$ for every possible $F$. The integer test encloses $m_*$ by evaluating $16m^2-33m+1$ at two rational endpoints. It checks that all $F$ other than the singleton types with $B_F=145153$ give $p<0.459493$. The remaining types give at most $p_*$ as stated.

## Attainment with the wrong sign for drift

Enter the core from $-X$, taking the center first. Extend the site $-2Y$ to $z=-3Y$ and continue straight in that direction with the decorated ray just constructed, starting its leaves at $z$. The gate has the single core neighbor $-2Y$ and $B_{\{-2Y\}}=145153$. This realizes $p_*$. The center's symbol 2 exits at $-Y$ after deleting the center, $+X$ and $-Z$. A straight continuation to $-2Y$ and then to $z$ is available. The [same count](gates.py) bounds the source and destination potentials separately at both endpoints of $0\le r\le1/30$, which contains $r_*$. Their difference is less than $-266000$ throughout.

This construction realizes an individual physical edge. The straight tail with only bounded side branches cannot by itself furnish a stationary zero-score law.

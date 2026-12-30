# Excluding a square with only one visible second neighbor

Use unit activity and the stationary lift with [ordinary occupations](../../joint/README.md#carrying-the-common-exterior). At a source $v$ call a site **visible** if it is a neighbor other than $v$ of at least one present child of $v$. These are the distinct sites at graph distance two. On the cubic lattice a visible site touches at most two children.

Write $E_*$ for the [continued square event](README.md) $E$ with **both** of these further restrictions.

* $V(v)\le-184320$.
* There are at least two visible sites, including the shared corner used by the path.

Let $S$ denote the [two near-minimum cases](outside.md). Let $T$ consist of sources with four children, nonzero incoming symbol and just one visible site $x$, shared by two children. No restriction on their order or the exterior of $x$ is needed. The two sets are disjoint.

**Theorem.** With $c=21/20$ and $Q=0.9994$, the stationary score satisfies
$$
\sigma-\Pr(E_*)\log 40+\Pr(S\cup T)\log c\le\log Q.
$$
In particular **$\Pr(E_*)>1/6147$ at zero score**. Thus a second visible site is compulsory on a positive fraction of the turning jumps. It need not touch the arm used by the path. The [signed response comparison](response.md) holds for this smaller event as well, by decreasing the conditional event probability on its right-hand side.

## Sharing the exterior on both paths

At a source in $T$ write $i,k$ for the children adjacent to $x$, with $i$ earlier in the order. The remaining two are leaves when $v$ is deleted. Let $R$ be the odds at $x$ after deleting $v$ and all four children. At most four neighbors remain there, so $1/16\le R\le1$. All parts outside this six-site configuration attach to it through $x$.

In units of the detached vacant weight of $x$, the occupied and vacant weights of $v$ are $1+R$ and $4(4+R)$. While $x$ is vacant either arm can be occupied. When $x$ is occupied both are blocked. The two unused leaves cancel from the conditional ratios. With subscripts denoting successive ordered choices, this gives
$$
p_v=\frac{1+R}{17+5R},\quad
p_i=\frac2{4+R},\quad p_{ix}=\frac R{2+R},\quad
p_k=\frac1{2+R},\quad p_{kx}=\frac R{1+R}.
$$
The later arm is still present as a leaf at $x$ on the early path. The conditional odds on that path are exactly half those on the late path.

On the [signed lift](../../joint/flow.md), local flips at $v$ and its children imply that individual allowed configurations on these sites have identical joint masses for fixed $x$, separately for ordinary and signed masses. In the linear perturbation by the signed masses only the common scale and $R$ can vary. The root log odds have derivative one, giving $\dot R=(1+R)(4+R)/3$. Differentiating the two log vacancies gives
$$
a_i=\frac{2(1+R)}{3(2+R)},\qquad
a_k=\frac{4+R}{3(2+R)}.
$$
The other two actions vanish. Both positive branches then take their unique exit to $x$. The score bound below works without assuming this split.

## A three-step estimate

Stop one edge **beyond** $x$. All continuing paths use one of the two arms and then step from $x$ to an exterior site. A step from $x$ to the unused arm would terminate. The sum of the two distinct strict-ancestor products, before summing the terminal heights on each arm, is
$$
L(R)=p_v(p_i p_{ix}+p_k p_{kx})=\frac{3R}{(17+5R)(4+R)}.
$$
In either order the exterior children of $x$ have messages $t_j=-\log(1-p_j)$ summing to $-\log R$. Indeed, the retained leaf contributes $\log 2$ in the early vacancy product, accounting exactly for the factor two above. Deleting $x$ disconnects the leaf. The orders of the exterior children can differ.

The [integer sweep](check.cpp) verifies these bounds on the same heights $U$ as in the [walk inequality](README.md#the-marked-path-inequality).

* Every height is at most $\min(0.65,0.4+7t/8)$, by lines 18 and 32.
* Every height on the 166,913 rows with nonzero incoming symbol and at least four legal exits is at least $0.85t-0.024$ for $0.060\le t\le0.096$. The test covers all five flags and all 71 lines at both endpoints.

The source lies in this interval since $p_v\ge17/277>0.060$ and $t_v\le\log(11/10)<0.096$. At the terminals use the **zero** flag. With up to four exterior choices, on either route their heights sum to at most
$$
B(R)=\min\left(2.6,1.6+\frac78\frac{1-R^2}{2R}\right).
$$
Here $-\log R\le(1-R^2)/(2R)$ by integrating or differentiating. The [rational test](geometry/single.py) gives
$$
Q^{-3}L(R)B(R)<\tfrac9{10}\,[0.85(p_v+p_v^2/2)-0.024]
\le \tfrac9{10} U(v).
$$
It subdivides $[1/16,1]$ into 240 intervals $[a,b]$ of width $1/256$. It uses $3b/[(17+5a)(4+a)]$, $B(a)$, and $p_v(a)$ respectively as upper, upper and lower bounds. The last inequality uses $t_v\ge p_v+p_v^2/2$. Since $0.9c^2<1$, the estimate permits two factors $c$ per block.

## Overlapping visits

Scan supported paths forward. At $T$ use the three-step bound. At $S$ use the [two-core bound](outside.md#replacing-the-single-steps) with its factors 3 or 5 reduced to $c$. Those blocks contain no other visit to $S$ before the terminal. Their only possible intermediate vertex with four children has three leaves, so cannot lie in $T$. A block at $T$ may contain another visit to $S\cup T$ at $x$, but never at its one-exit arm. The two factors $c$ cover all such visits. Always reset the flag to zero at the terminal of a block. The estimates hold for every starting flag and the chosen terminal flag.

At any other source use one ordinary marked step. Each penalty charged by such a step comes from a preceding ordinary step, since a reset flag cannot charge one. Its originating source was outside $S\cup T$, so the pair belongs to $E_*$. A pair straddling a block boundary might go uncharged. This is harmless since $1/40<1$ and charging every $E_*$ can only decrease a path weight. Near the end stop when fewer than four steps remain. The bounded number of remaining choices, heights and rewards costs a fixed constant.

As in the [stationary path argument](outside.md#replacing-the-single-steps), iteration now bounds the sum of supported strict-ancestor products times $40^{-\#E_*}c^{\#(S\cup T)}$ by $C Q^n$. Apply log-sum to the path distribution conditional on the initial state. The entropy chain rule and stationarity give the theorem on division by $n$ and passage to the limit.

## Why the single-step test fails

Keep $v=0$, its four children $X,Y,Z,-Z$, the corner $x=Y+Z$, and the ray $x+nY$ for $1\le n\le m$ with $m\ge2$. Use the incoming word `010103404143` including the initial symbol. In the source frame the start of this word is $(2,0,1)$ with incoming direction $-X$. A straight past on $(n,0,1)$ for $n\ge3$ can be prepended. The [finite check](geometry/single.py) runs the deletions forward. The finite prefix deletes no point of the star or corner and all its deletions have $Y$ coordinate at most one, disjoint from the ray. Longer straight pasts merely add deletions on the same past line. Thus the construction allows arbitrarily long past and future.

In the order $X,Z,-Z,Y$ the early arm $Z$ has only exit 4 to $x$. Its flag is 3. The ray gives $1/2\le R\le2/3$ by the path recurrence, with $R=2/3$ at $m=2$. Hence $p_{ix}\in[1/5,1/4]$, $0.22\le t_{ix}\le0.29$ and $p_i\ge3/7$. The exact walk test follows the word from row zero to row 228934, then to 11788 and 9429. It verifies $U_i\le0.0056$ and $U_{ix}\ge0.41$ on the indicated range, so
$$
p_i U_{ix}>30 Q U_i .
$$
Dropping the penalty in just this row therefore fails even on physical data with the exact one-child odds relation. This diagnoses a limitation of these particular heights. The three-step estimate proves that the entire family can nevertheless be exempted. It leaves open how to treat all one-exit destinations when other sites of the second shell are present.

Run `bash consistency/reversals/turns/replay.sh` for the height tests and `python3 -B consistency/reversals/turns/geometry/single.py` for the rational bounds, path and response checks. The latter uses a perturbation at the ray tip for each finite test. The general signed identities above follow from the flip equations.

# How to check the mixed triple calculation

Lunars Research · 27–28 December 2026

## Point and comparison

Keep the [ten-pin exterior](candidate/weights.txt) fixed throughout. The SHA-256 digest is `ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562`. The hard-core laws $p_i$ on the radius-five ball have activity one except for the five types of terminal sites. Each field assigns terminal activities in the order $500,410,320,311,221$ of sorted absolute coordinates, of respective multiplicities $6,24,24,24,24$. Radius here means graph distance on the cubic lattice. The ball has 231 vertices and 510 edges. There are 63 sites in the observed radius-three window, including the origin $o$. Write $L_j$ for shell $j$.

Set $P=\sum_i w_i p_i$ and $D=\sum_i d_i p_i$. Fields 0 to 8 and 37 are active. The two starred entries follow from $\sum d_i=P(o=1)=D(o=1)$. The [arithmetic program](../Lunars-Cubic-Mixed-Triples-Arithmetic.py) reconstructs both using integer root counts. For query $q$ the response is
$$
R=(-1)^{\lVert q\rVert_1}
\left(\frac{D(E,q=1)}{P(E,q=1)}-\frac{D(E,q=0)}{P(E,q=0)}\right).
$$
The support contains two distinct sites $a,d$ in $L_1$, one site $b$ in $L_2$ and eight sites in $L_3$. If $q$ belongs to it, $E$ fixes the other ten sites and the root is vacant, occupied or free. If $q=o$, $E$ fixes all eleven sites. Both branches must be legal. Each legal branch has positive probability, since the unspecified sites can all be vacant. Root codes are 0, 1, 2 and 3 in the stated order. The upper bound one and the earlier value T1 are distinct tests.

## Orbits and legal rows

The 48 signed coordinate permutations preserve the ball, the fields, the root and the response. All $15\cdot18=270$ choices of $(\{a,d\},b)$ lie in the twelve disjoint orbits tabulated in [the results](RESULT.md). In particular, a common neighbor on shell two forces the first sites to be perpendicular, and is their sum. The program [census.py](src/census.py) constructs the orbit dictionary and checks the 270 keys. Let $G$ fix $b$ and preserve the unordered pair. The number of orbits of outer subsets of size $j$ is
$$
\frac{1}{|G|}\sum_{g\in G}[z^j]\prod_{C\text{ a cycle of }g\text{ on }L_3}(1+z^{|C|}).
$$
Average counts of invariant assignments and queries over the same group. Multiplying the identity count by $48/|G|$ gives the labelled count. This handles support stabilizers, including reflections that exchange the first sites. A query can lie only on a singleton cycle of the chosen symmetry.

All edges on the nonroot support form a star centered at $b$, with possible isolated sites. For one invariant support let $x,y$ be the numbers of cycles adjacent and nonadjacent to $b$ on the other ten sites. Let $s,t$ count the singleton cycles of these two kinds. Count a fixed vacant root or a free root separately. Each gives
$$
(s+t)2^{x+y-1}+t2^{y-1}+2^y.
$$
The three terms refer to $b$ vacant, occupied and queried, respectively. A zero multiplier kills any term with exponent $-1$. For an occupied root, remove all first-shell cycles from the four counts and apply the same formula since those sites must be vacant and cannot be queried. Write $u,v$ for adjacent and nonadjacent outer cycles only. A root query has $2^{u+v}+2^v$ possibilities since both first sites must again be vacant.

A comparison is unforced when no fixed nonroot vacancy borders a common fixed occupation. When $x=0$ the first formula is unchanged. For $x>0$ and a vacant or free root the unforced count becomes
$$
(s+1)2^y+t2^{y-1}.
$$
Indeed an occupied center forces a vacancy. A vacant center forbids occupied neighbors for an unforced row. A queried center requires its neighbors vacant but cannot force them in both branches. A fixed occupied root always forces at least one first-site vacancy. A root query gives $(1+\mathbf 1_{x=0})2^v$ unforced choices. The independent [graph recursion](src/detach.cpp) matches each count for each root status, both up to symmetry and with labels.

## Credits and exact zeros

Removing a vacancy forced in both branches leaves the response unchanged and transfers the comparison to a previously checked level. The same conclusion does not follow from an occupation on only one side of a query. Count the union of forced rows and the two previously swept mixed lists, replace and spread. The [overlap code](src/prior.cpp) works on the original stored masks with their stabilizers. Python verifies the earlier batch digests, distinctness, orbit counts and agreement with the earlier [remaining profile](../pkg10/ten/proof/remaining.tsv).

Delete fixed sites and the neighbors blocked by fixed occupations. If the component of the query has no unblocked path to shell four, its partition factor is independent of the exterior field. That factor cancels in each ratio, so the response vanishes. The graph search and the interval sweep must agree on all such zeros in classes and labels. Subtract only the separated comparisons outside the union already counted. The earlier isolated-site credit was for exactly one first-shell site, so it has empty intersection here. The [preceding ledger](../second/proof/reconcile.log) receives only the residual comparison count. A new row means one still uncredited before this sweep. Old rows can be unforced, and all rows are included for the gross maximum.

## Global ratio bounds used for clipping

The ratios in the numerical screen are clipped to $[-5,5]$. The [rational calculation](src/global_bound.py) checks the two global inequalities directly from the [prior multipliers](../pkg10/ten/candidate/dual.json) and [integer counts (compressed)](../../tables/a11refit/lattice.txt.xz). The positive bound is below 3.568 and the negative magnitude is below 3.901. The multipliers came from the earlier point certificate. The present calculation needs only the 22 ordered edges in its two universal rows.

For completeness, condition on any full legal window configuration. The occupied third-shell sites force a subset of $L_4$ vacant. For field $j$ the weight on the set $A$ of fourth-shell vacancies is proportional to
$$
\prod_{u\in L_5:\ N(u)\subseteq A}(1+t_j(u))
$$
subject to containing that forced set. Each factor is log-supermodular, so the measure before imposing the forced set is positively associated by the FKG inequality. The conditional exterior partition-function ratio for $i$ against $j$ is the expectation of the analogous product with factors $(1+t_i(u))/(1+t_j(u))$. When $t_i\le t_j$ coordinatewise this product decreases with $A$, and forcing vacancies cannot raise its expectation. The no-forcing value is attained by the empty window. In the reverse order bound the product pointwise by its value with all fourth-shell sites vacant. Include the field normalizers in both cases. This gives $p_i(E)\le B_{ij}p_j(E)$ also for partial events by summing over completions. Choose the ordering separately on each edge.

For each sign $\sigma$ use the stored nonnegative multipliers $\mu_{ij}$. If all coordinates of
$$
g w-\sigma d+\sum_{ij}\mu_{ij}(e_i-B_{ij}e_j)
$$
are nonnegative, pairing with the field event vector proves $\sigma D(E)\le gP(E)$. The [trace](proof/global.log) records the rational bounds, rounded outwards. This check uses the archived integer all-window and empty-window normalizers. The [second counter](proof/controls.log) reproduces all 39 unrestricted, empty-window and occupied-root totals for the 13 fields that enter these inequalities.

## Moment tables and exhaustive scan

Store the mass and signed mass of events that prescribe occupations only, with root states separate. Slots 0 to 7 give the subsets of $(a,d,b)$ in that bit order. An adjacent pair of occupations is impossible, as is an occupied root together with either first-shell occupation. Exclude the neighbors of $b$ on shell three only in slots with $b$ occupied. The [index](src/lookup.hpp) maps these subsets to standard tables by a signed permutation, checking every required slot. The domains are the empty set, a single first site, two first sites in either orientation, one second site in either shape, the four possible nonadjacent first and second pairs and six independent triples. The six other triples require no joint occupation table.

The order-eight arrays for the empty and diagonal-only inner sets use prefixes of earlier arrays after verifying the larger digests. [The earlier digest list](../second/proof/shared.log) and the [first-site tables](../three/proof/grids.log) supply reference checks. Full replay computes all arrays anew. Within a fixed table each segment enumerates all active fields and writes disjoint rows in a common order. Different segment boundaries change the set of shared intermediate patterns. They do not change the order of additions within an individual event. The recorded array digest is independent of segmentation. A failed segment receives no credit. The replay checks all final table digests.

The [positive transfer](src/stream.cpp) joins two 106-site halves across a 19-site section. The [inherited transfer argument](../pkg10/ten/proof/method.md) and [error review](../pkg10/a10intervals/REVIEW.md) give the path length and floating-point assumptions. A directed allowance of $2^{-30}$ on both sides of each coefficient covers relative error in the positive summation. [Coefficients](src/coefficients.py) use rational scaling and one outward binary64 step. Take another outward step after multiplication, then floor or ceil on the $10^{-16}$ grid. The [budget check](src/budget.py) verifies the arithmetic constants. An empty moment costs less than $3\cdot 10^{16}$ units and each other moment less than $4.4\cdot10^{15}$, summed over root states using the largest absolute endpoint. Hence $2047(4.4\cdot10^{15})+3\cdot10^{16}<2^{63}$ protects every partial signed sum.

From occupied set $I$ and vacant set $V$, the exact branch is represented by
$$
\sum_{J\subseteq V}(-1)^{|J|} M(I\cup J).
$$
Take opposite endpoints on subtraction. [Direct indices](src/lookup.hpp) cover sizes through six. Sizes seven and eight use a bit vector of canonical positions in lexicographic order with prefix counts. The index checks every stored lookup of these two sizes. The generator enumerates the eight outer sites in strict order and asserts the orbit counts, streaming blocks of up to 262,144 supports.

In the [sweep](src/paired.cpp) bits 0 through 4 are outer sites, 5 and 6 are $a,d$, 7 is $b$ and 8 through 10 are the last three outer sites. After subtraction on the first eight bits, an exact three-bit transform supplies the eight remaining spin patterns. The [packed grid](src/packed.hpp) stores for each choice of the ten bits other than 6 the intervals with $d=0$ at root states vacant, occupied and free, followed by the interval with $d=1$ and a vacant root. In the last case a free root has exactly the same value. An occupied root is impossible. With $b$ occupied the grid disables neighboring occupations on all other bits, treating the bit 6 conflict through its zero moments. Bit 7 has even query parity, all other nonroot positions have odd query parity. Each cube edge and the valid root comparisons are scanned. This layout changes storage only.

At 26 supports in the first block of each geometry a separate [scalar routine](src/pairedscalar.hpp) selects a possibly different rotation, searches the canonical arrays by binary search, and applies differences in reverse order. It checks both endpoints on all $2^{11}$ assignments for every ordinary root state, including impossibilities. It then checks scalar screening, comparing the high and error flags and zero counts. This is a sample of the implementation. The earlier graph calculation gives the independent exhaustive check on structural zeros.

Use IEEE round-to-nearest with no fast math or contraction and masked floating-point exceptions. A coarse binary32 pass uses a margin of $4\cdot10^{-6}$ and rechecks candidates in scalar arithmetic with a $3\cdot10^{-6}$ allowance. A legal event with nonpositive lower mass would receive a conservative interval. Impossible branches have exact zero mass. A possible zero passes only by the graph test. The trace requires zero unresolved rows and zero failures. The [reconciliation](src/reconcile.py) checks consecutive blocks, all transfer ranges, all fields, independent-support counts, class and label counts of zeros, and the disjoint ledger.

## Selecting extrema

Retain the intervals reaching the binary64 screening threshold before applying the running maximum. Use 0.96 for geometries 10–19. Geometry 20 gave no survivors at 0.96, so repeat it at 0.93. Compare all block counts and zero diagnostics with the [original trace](proof/original20.log) and verify that every retained interval ends below binary64 0.96. Use 0.94 for geometry 21, chosen in advance of that run. This parameter only controls retention for exact maxima. It does not alter the zero or unit tests. Compare each upper endpoint with the best lower bound in its population. Use the gross lower bound on forced rows, the unforced lower bound on previously credited unforced rows and the new lower bound on new rows. These choices retain all relevant maximizers since the smaller populations have weakly smaller lower bounds. The [selection script](src/peaks.py) repeats classification using independent bit masks and an alternative orbit representation. It also resolves uncertainty at 0.99. The [frontier counter](../a11refit/count.cpp) and [diagonal counter](src/second.cpp) evaluate the selected events over integers. Compare paired branch vectors across the ten active fields and use fractions to order all survivors. Decimal endpoints in the reports are outward bounds unless identified as truncations. The exact recounts cover candidates, with exhaustive exclusions supplied by the interval sweep.

The [sample](src/sample.py) fixes the eight outer sites, including a query taken in both states. Prescribe one vacant first-shell site and a second-shell site in each state, in six orientations. Request all 63 one-site marginals under every active field, once with a free and once with an occupied root. The occupied-root totals must equal the corresponding marginals with the root free. By differences obtain the vacant-root values and both spins at any of the five remaining first sites. This checks $6\cdot2\cdot2\cdot5\cdot2\cdot3=720$ branch enclosures over all twelve geometries. The [enclosure check](src/spot.py) reconstructs these branches by binary search and arbitrary-precision inclusion-exclusion. The short review checks sample scores from the integer data. Full replay also compares with the rebuilt grids.

## Testing a move to the third shell

Use the same query and root condition. Release one fixed interior site, add one previously unused outer site in either state and leave everything else unchanged. A move requires both branches legal and a strictly larger response. The [move search](src/moves.py) uses earlier retained intervals for [two first-shell sites](../two/RESULT.md) or [one site on each shell](../pair/RESULT.md). These are premises only for the replacement conclusions. The earlier screens start at binary64 0.96 and 0.97, both strictly below rational $97/100$. Thus for a source above $97/100$, every possible strict improvement must be in the earlier lists. Check the completion records and support counts. Include all images under the interior stabilizer. Rotate the retained pair after each release, carrying query and occupation mask along, then look up each added spin. This also handles targets with forced pins.

[Threshold checks](src/threshold.py) distinguish a certified gain, a certified non-improvement and overlapping intervals. When needed to answer the unrestricted single-move question, recount both endpoints of an unresolved comparison with both integer algorithms. The same script handles source thresholds and checks the earlier integer controls. No equality counts as a strict gain. The absolute profile bound and the disjoint ledger do not use the move test.

For a common destination list, transform a source into **every** signed frame making the query coordinates nonnegative and nonincreasing. Try the permitted releases and spins separately at each destination. A common list must work in each frame with the choice of move allowed to depend on the source and frame. The [minimum-list calculation](src/rule.py) forms two set families, using certified and possible improving destinations respectively. In either family remove duplicate sets and supersets. A list hitting every remaining set must hit the first one. Branch on every member of that set, delete all sets hit and repeat. Retain all shortest solutions. A list hitting the certified family works. The optimum for the possible family is a lower bound on the number required. When their lengths agree the minimum is exact. Agreement of the entire solution sets also proves the count of distinct shortest lists.

## Sharp cutoff and local integer test

In the unforced population call a comparison aligned if the root is free, the query is outer, the two first-shell sites are perpendicular unit vectors $a,d$, the second-shell site is $a+d$, the three inner sites are vacant, and the only prescribed occupations are $3a,3d$. [The cutoff calculation](src/sharp.py) checks the description both by coordinates and by adjacency. Aiming to bound the exceptions, compare the unforced maxima in all other geometries with the largest unaligned unforced response in geometry 10. For the latter case the lower endpoint of one exception is already above 0.97. Thus only the complete retained list above that threshold can matter. Recount every candidate that could attain this exceptional maximum and verify all bounds by rational comparisons.

[The direct test](src/elite.py) finds the seven unforced shared-neighbor classes above 0.9795. The [cutoff trace](proof/sharp.log) excludes a further aligned value between the sharp cutoff and 0.9795. Release the second-shell vacancy, request all 63 single-site occupied marginals for each query spin under each field, then subtract a marginal from the total to prescribe the corresponding vacancy. Each such difference gives an exact integer branch weight. Reinstating the second-shell vacancy supplies the original comparison. Check all 140 original weights against the second integer algorithm. For replacement, there are 30 unused third-shell sites and two spins per destination, or 420 proposals over the seven classes. Compare every resulting rational response with its original value. Also check the corresponding intervals whenever the earlier pair table retains them, requiring every strict improvement to be present.

For these seven classes repeat the normalized-frame covering calculation using only integer-derived gains. Check the same optimum by direct enumeration of all destination sets through the optimum size. Within a list, take the best gain available separately for each class in each frame. Minimize over class and frame, then maximize this guarantee over shortest lists. The [seven-class trace](proof/elite.log) gives the resulting rational bounds and a specific optimal pair.

## Two examples forcing the length of a vacancy list

Use the two explicit common-neighbor examples in [the results](RESULT.md). In each, free each of the three interior pins separately and count one-site marginals as in the preceding test. All 360 proposals have both branches legal. Check the original totals by dropping and reinstating each of the three vacancies and comparing to the other integer algorithm. This gives three separate reconstructions of each of 40 original field totals. Compare each target response with its source by exact fractions. The [verifier](src/necessity.py) depends on the rational mixture and integer counts, independently of earlier pair lists. Inspect the [destinations](proof/necessity.log) in all six permutations of the query frame to obtain the lower bound and the only possible shortest list. Its sufficiency on the remaining classes uses the earlier tables.

## Recovery and verification scope

After one interrupted scan, later working runs enabled the optional [block recovery routine](src/resume.hpp). It flushes the high list and records its length, the block endpoint support masks, the best lower bound and cumulative counters at each block boundary. Within the same run, a restart uses the same arrays after digest verification, repeats the initial scalar test and checks the block endpoints as it enumerates. It discards any uncommitted high records and reruns the incomplete block. A separate [deliberate interruption test](proof/restart.log) matched all high intervals and counts on three blocks of the first geometry. Geometry 21 resumed after 15, 146 and 151 complete blocks. Each restart checked the digests and block endpoints. [The supplementary comparison](proof/confirm.log) matches the first 146 block records and the saved byte digest of all 47,278 intervals at the second interruption. Separate executions with recovery disabled reproduced the first 15 blocks and blocks 146 through 152, including 20,643 and 917 retained intervals respectively. The [checker](src/confirm.py) verifies the archived replays. Running incumbent messages can disappear on a restart. The full list of intervals survives separately and supplies the maximum and screening counts.

The packaged fresh replay uses the ordinary path without recovery. Neither the arithmetic program nor the short checks silently substitute for a fresh sweep.


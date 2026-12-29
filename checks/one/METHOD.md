# Verifying an entire class of ten-pin responses

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

Research note · Cubic lattice · Unit activity

## What is being checked

Fix the two arrays $(P,D)$ at the [ten-pin refit](../pkg10/ten/candidate/weights.txt). Keep the [finite system](../pkg10/ten/proof/result.md) and the [earlier normalization and branch conventions](../pkg10/ten/proof/method.md). Let $L_j$ be the sites at Manhattan distance $j$ from the origin. A support in this calculation has the form
$$
 S=\{a\}\cup B,\quad a\in L_1\cup L_2,\quad B\subset L_3,\quad |B|=10.
$$
The root is outside $S$. Either query $q\in S$ and fix the other ten spins of $S$, using each of the three root statuses, or query the root and fix all eleven spins. Require both branches to have positive probability. Test
$$
 R=(-1)^{\|q\|_1}\left(\frac{D(E,q=1)}{P(E,q=1)}
             -\frac{D(E,q=0)}{P(E,q=0)}\right)\in[0,1].
$$
Each comparison uses the same global arrays. In particular, there is no per-orientation choice of weights. Passing this family is a necessary part of feasibility through ten pins.

## Symmetry and exhaustive supports

All ten active terminal laws are invariant under every signed permutation of the three coordinates. This permits quotienting the calculation for this pair. No assumption about averaging arbitrary feasible pairs is needed.

| Domain | Fixed site $a$ | Stabilizer order | Sites of $L_3$ compatible with occupied $a$ | Full support orbits | Orbits with no internal edge |
|---|---|---:|---:|---:|---:|
| 1 | $(-1,0,0)$ | 8 | 38 | 59,170,384 | 59,170,384 |
| 2 | $(-2,0,0)$ | 8 | 33 | 59,170,384 | 11,587,130 |
| 3 | $(-1,-1,0)$ | 4 | 34 | 118,263,548 | 32,807,411 |

Since $a$ is the unique interior site, each orbit has exactly one of the three types. Two configurations with a fixed representative for $a$ are equivalent exactly when a symmetry fixing $a$ identifies their remaining data.

Space (`src/space.hpp`) lists lexicographically first sorted subsets by increasing position. If a partial subset is beaten by a symmetry, its increasing continuation cannot repair the first difference. When a partial subset equals its image, a possible next site must be no later than its image. Otherwise, at the first difference in favor of the partial subset, a new image earlier than that site is forbidden, and equality is tested by comparing the extended sets. These are exactly the extension tests used in the enumeration. Independently, the number for order $d$ is the group average of
$$
 [z^d]\prod_C(1+z^{|C|})
$$
over cycles on the allowed third-shell sites. The code checks every level, the complete support count and the agreement of the edge-free subsequence with the compatible list.

## Counting the comparisons

The fixed-cycle checker (`src/census.py`) uses the following formulas. For a fixed ten-subset of the third shell under a given symmetry, let $A,B$ count selected cycles touching and avoiding the anchor's neighbors, respectively. Here touching means that the sites of the cycle are adjacent to $a$. Let $U,V$ be the corresponding singleton counts, $H=2^B$, $J=2^{A+B}$, and $s=1$ for a second-shell anchor and zero otherwise. Put
$$
 c_0=(U+V)J/2,\qquad c_1=H+VH/2 .
$$
In order of vacant root, occupied root, free root and queried root, the four numbers are
$$
 (c_0+c_1,\;c_0+s c_1,\;c_0+c_1,\;J+sH).
$$
Indeed, a vacant anchor allows either spin on every selected cycle. An occupied anchor forces its neighboring cycles vacant. A nonroot query must be a fixed point, counted once for its two branches. A root query excludes a fixed occupied neighbor of the root.

For the disjoint count, first delete rows with a vacancy forced by a different fixed occupation or by an occupied root. Those rows already follow from the earlier levels. The occupied branch of the queried site does not by itself justify such deletion. When $A>0$, a retained occupied site incident to an internal edge must be the query. Thus, writing $e=c_0+c_1$ when $A=0$ and $e=(1+U)H+VH/2$ otherwise, the remaining counts are
$$
 (e,\;s e,\;e,\;J+sH\ \text{if } A=0\text{ and }H\text{ otherwise}).
$$
Averaging over the stabilizer gives the orbit count. The identity term multiplied by the orbit size of the anchor gives the labelled count. The code sums the two second-shell types and checks both shell totals against the previous shell-profile census. The [geometry review](../a11geo/REVIEW.md) independently splits off the previously computed mixed supports, including the overlap with disconnected comparisons.

## Direct moments

For a fixed root spin, each entry is the mass of the event that a specified subset is occupied. All other spins apart from the root are free. We evaluate all third-shell orders zero to ten once under the full group. For the second table require the fixed anchor occupied and quotient by its stabilizer. Entries containing an edge are exactly zero. A first-shell anchor with the root also occupied is impossible. The mask generator (`src/masks.cpp`) and the moment transfers use the same level offsets.

| Table | Number of representatives | Stored root states |
|---|---:|---:|
| Third shell alone | 14,644,335 | 2 |
| With first-shell anchor | 87,734,780 | 1 |
| With axial second-shell anchor | 18,873,211 | 2 |
| With diagonal second-shell anchor | 52,252,637 | 2 |

The direct producer (`src/tabulate.cpp`) and the streamed producer (`src/stream.cpp`) use the earlier positive transfer on the 231 sites of the radius-five ball. A diagonal plane of 19 vertices separates two sets of 106. A fixed split and orientation masks encode pinned occupations in the two halves, required central vertices and blocked central vertices. The pattern code (`src/pattern.hpp`) chooses one of the four body diagonals using the same cost as the original producer and reduces each half by the coordinate permutations of that half. A first-shell occupation blocks the central origin. The only possible pinned central site is a second-shell anchor.

For a field, table entries on opposite sides are multiplied at the same compatible central occupation and summed over that occupation. Sorting changes the visit order between different requests. It preserves the descending submask order within one sum. Every stored task is unpacked and checked for consistency with its plane and allowed masks. Every 97th task of each tile also goes through the earlier planner. Each tile is checked for a bijection of its output indices. Both unpinned root control counts are checked per field. One first-shell scratch buffer uses a temporary file. The source transformation (`src/lowmem.py`) changes allocation and pointer ownership only.

The [transfer estimates](../pkg10/ten/proof/method.md) and [arithmetic review](../pkg10/a10intervals/REVIEW.md) apply. Fixing more occupations merely removes nonnegative contributions. The coefficient routine (`../pkg10/ten/src/coeff.py`) reconstructs the rational weights and normalizers and applies a relative allowance of $2^{-30}$ on the outward side, taking the coefficient sign into account. After multiplying by a raw count, the program steps to the neighboring binary64 number in the required direction and rounds out to an integer in units of $10^{-16}$. Compilation disables contraction and unsafe floating-point transformations. All ten field contributions are added separately.

## Exhaustive interval comparisons

An assignment with occupied set $I$ and vacant set $V$ has mass
$$
 \sum_{J\subseteq V}(-1)^{|J|}M(I\cup J).
$$
Subtraction exchanges the lower and upper endpoints of the second argument. In the sweep the low eight bits encode seven outer sites and the anchor. Transforms for these bits are reused for the eight choices of high bits. The remaining three differences finish all 2,048 assignments. An outer moment of size at most nine uses the colex rank plus a level offset. The table stores both the plain and the joint ordinal, requiring equality on every collision and the correct number of distinct images. At size ten a compact bit index (`../pkg10/ten/src/compact_index.hpp`) finds the plain ordinal under all 48 symmetries. The joint ordinal is the rank of the compatible subsequence or an exact zero. The support arrays use discardable file-backed pages.

For every nonempty occupation the program checks that the sum, over root states, of the largest absolute grid endpoint per state is less than $4.4\cdot10^{15}$. For the empty occupation it checks $3\cdot10^{16}$. Every partial difference and root sum is bounded by
$$
 2047(4.4\cdot10^{15})+3\cdot10^{16}<2^{63}.
$$
The response code uses the [previous grid routine](../pkg10/ten/src/grid.hpp) directly. The prior universal bounds on the signed ratios justify clipping at $[-5,5]$. The [independent budget check](../a11refit/REVIEW.md) also verifies those bounds. The kernel compares all possible directions using the sign of the queried site. The vector filter allows $4\cdot10^{-6}$ and the scalar comparison allows $3\cdot10^{-6}$ for the endpoint arithmetic. The larger margin protects the filter. A structurally illegal occupied subset has all supersets zero. If an interval includes zero, the program can settle it as exactly zero only when the query component has no unblocked fourth-shell contact. Under this condition the component's conditional law is independent of the field and the signed response vanishes. The structural counts must also match the independent census before crediting a domain.

The scalar validation (`src/scalar.hpp`) uses a different lookup and difference order on 26 supports per type, including consecutive supports to exercise reuse. It checks every stored score, legality flag and aggregate outcome against scalar comparisons. The branch checker (`src/spot.py`) applies arbitrary-precision inclusion-exclusion at every interior extension of the three selected old peaks and compares both masses with exact counts, including illegal branches. These checks supplement the enumeration.

## Certifying the leaders

The reporting hook (`src/peaks.hpp`) starts its lower bound at 0.98. It observes only rows passing the original near-threshold filter. For any such row with enclosure $[l,h]$, save the row unless $h$ is strictly less than a lower bound already seen. Then increase that lower bound to at least $l$. An older value read by another thread can only cause an extra record. Every domain must produce a valid lower bound strictly above 0.98. Thus the filter omits no maximizer. The validation samples do not initialize the bound.

The exact checker (`src/leaders.py`) retains all rows whose upper endpoints reach the final lower bound and groups them under all signed permutations. It requests both branches under all ten fields from the [independent integral frontier transfer](../a11refit/count.cpp). The resulting rational responses must belong to the interval of each matching row. Every orbit attaining the maximum must include all its occurrences on the canonical support. A maximum for one domain is a statement about that domain alone.

## Disjoint credit

The trace checker (`src/reconcile.py`) requires a continuous partition of the common table, every field, every progress block, all support and structural-zero totals, and zero pending, low, high and failed supports. Its count starts at the archived coverage. It adds all newly covered classes in completed domains after forced-vacancy and mixed-support subtraction, the extra separated queries outside those domains and the independently counted isolated first-shell pins. That last family requires a second-shell site as well, so it has no one-interior overlap. See [the two reductions and their independent enumerations](../a11geo/REVIEW.md).

The certified fraction is a count of constraints. No statistical assumption about the remaining region or extrapolation to arbitrary exteriors enters the calculation.

## Separating old peaks from new ones

A second implementation selects the contenders (`src/second.py`) in a different order of coordinates. It evaluates the ten control normalizers and both branches of every candidate with the mixture review’s [diagonal transfer](../a11hull/layers.cpp) and an explicit central-plane filter (`src/second.cpp`). A plane bit in the compatible-block index is 1 for a vacancy. The two independent ten-dimensional integer vectors for every pair of branches must agree, including multiplicities.

The membership check (`src/origin.py`) looks for a vacancy forced by a different fixed occupation, then tests the orbit against all earlier replacement and dispersed support masks. It verifies each batch digest from the previous proof. A one-interior support cannot lie in the earlier pure shell, inner-only or all-neighbor families. A positive candidate cannot be a separated query. The isolated-pin extension needs a second interior site. Consequently the greatest positive response outside the earlier coverage in this domain survives exactly these filters.

The first-shell leader itself survives. For each second-shell type, save every row attaining the 0.98 upper reporting threshold before the running maximum discards any rows. The axial case required a second sweep for this information. The additional check (`src/focus.py`) requires the number of distinct supports in the complete list to match the sweep's high-support counter. It checks inclusion of the recorded contenders, compares every progress block between the axial runs, filters earlier coverage and forms a new cutoff. A second route uses vertex bit masks for the same deletion and membership tests. The counters evaluate any remaining contenders as above. If no new row reaches the reporting threshold, the sweep certifies a strict upper bound of 0.98 and supplies no exact maximizing class for that restricted part.

All thresholds here are for identifying contenders. Substituting another response threshold for the upper feasibility limit of one would be a different test.

The threshold check (`src/threshold.py`) extends both exact transfers to the one additional diagonal class straddling 0.98. Its exact value is below the cutoff. The high-response census (`src/high.py`) groups rows by signed permutations and intersects the enclosures of images before counting classes and labels. This count concerns the previously open parts of the two second-shell domains. The first-shell sweep retained candidates for its maximum, without recording every threshold crossing.

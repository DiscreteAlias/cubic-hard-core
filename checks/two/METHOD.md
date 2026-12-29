# How to check the two-site calculation

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

Lunars Research · 27 December 2026

Use the response and support definition in [the result](RESULT.md). The [point](candidate/weights.txt) has SHA-256 ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562. The comparison uses the same ten active terminal fields, unpinned field normalizers, two dependent signed weights and 231-site unit-activity ball as the [ten-pin calculation](../pkg10/ten/proof/method.md). All claims here concern this point.

## 1. Census on an unordered pair

Fix $A=\{-e_1,e_1\}$ or $A=\{-e_1,-e_2\}$. The stabilizers $G_A$ in the full lattice point group have orders 16 and 4. A symmetry can exchange the sites. With the pair fixed, two supports are equivalent precisely when a member of $G_A$ identifies their outer subsets. The codes use domain numbers 2 and 3 for the opposite and perpendicular pairs. Domains 0 and 1 are moment tables without an anchor and with one anchor respectively.

For $g\in G_A$, let $\mathcal C$ be the cycles on the 38 outer sites, $c$ the number of pair cycles and $h$ the number of fixed sites in the pair. Define

$$
 N=[z^9]\prod_{C\in\mathcal C}(1+2z^{|C|}),\qquad
 B=\sum_{C:\ |C|=1}[z^8]\prod_{J\ne C}(1+2z^{|J|}).
$$

A selected cycle can be assigned either spin because all selected sites have odd parity. A nonroot query has to be a fixed point. Marking one selected singleton as query leaves only the other cycles to color. When the root is occupied the two adjacent sites must be vacant and neither can be queried. Querying the root also forces both sites vacant for the occupied branch. Thus each symmetry fixes the following numbers of comparisons.

| Root | Fixed comparisons |
|---|---:|
| Vacant | $2^c B+h2^{c-1}N$ |
| Occupied | $B$ |
| Free | $2^c B+h2^{c-1}N$ |
| Query | $N$ |

Average over the stabilizer for classes. Multiply the identity term by $48/|G_A|$ for labels. Replacing the factor 2 by 1 in $N$ gives uncolored supports. census.py (`src/census.py`) computes these polynomials independently and checks every prefix level against the mask enumeration (`src/space.hpp`). Lexicographic pruning is the same as in the [one-interior enumeration](../one/METHOD.md). All assignments on the canonical support are included, so a symmetry exchanging the two anchors never imposes equality of their spins.

## 2. Disjoint credit

detach.cpp (`src/detach.cpp`) counts all separated queries using the [earlier path algorithm](../a11geo/REVIEW.md). For such a query the free component containing it cannot reach an unblocked fourth-shell contact after deleting the pinned sites and neighbors of fixed occupations. Its conditional distribution is then independent of the terminal field. The two signed ratios are identical and $R=0$. prior.cpp (`src/prior.cpp`) verifies the overlap on the earlier mixed supports by component exploration. The census (`proof/census.log`) also recomputes the digest of every earlier mixed batch, intersects its support orbits with this profile and checks the labelled counts.

Only an occupied root forces a removable nonroot vacancy on this odd profile. In a root query the root is never fixed in both branches, so this deletion argument cannot use it. Charge all legal occupied-root comparisons to the earlier levels. Then subtract the remaining old support rows, followed by separated rows outside both prior sets. The old isolated-pin credit requires a second-shell site. The full sweep includes these overlapping tests, which also allows a maximum on the entire profile. reconcile.py (`src/reconcile.py`) checks complete block coverage, field lists, absence of pending or failed comparisons and equality of the structural-zero counts to those from the path search (both classes and labels).

## 3. Full sweep

For a fixed root state define a moment by requiring the indicated nonroot subset occupied. Unspecified sites are free. The necessary sets are a subset of the nine outer sites with zero, one or both pair sites required occupied. If any first-shell site is required occupied, the root-occupied moment vanishes. The other moments are positive.

| Domain | Order on $L_3$ | Representative moments | Root states stored |
|---|---|---:|---:|
| 0 | 0–9 | 4,771,398 | 2 |
| 1 | 0–9 | 28,564,396 | 1 |
| 2 | 0–9 | 14,301,382 | 1 |
| 3 | 0–9 | 57,049,102 | 1 |

The positive transfer (`src/stream.cpp`) splits the ball at a 19-site diagonal plane, with 106 sites on either side. Pinned occupations on the odd shells lie off the plane. The halves are joined at compatible central masks. The per-request summation order is preserved when sorting work. Each packed task is unpacked and checked. Every 97th request of a tile also uses the preceding planner. The working allocation (`src/lowmem.py`) puts one scratch buffer in a temporary file. In this run the old first two grids were reused through order nine, then regenerated and compared byte for byte on the required ranges. The hashes (`proof/grids.log`) cover just the prefixes used. Full replay regenerates all four.

The [numerical assumptions and bounds](../pkg10/a10intervals/REVIEW.md), [transfer analysis](../pkg10/ten/proof/method.md) and [preceding method](../one/METHOD.md) apply without changing the field arithmetic. Extra pins suppress terms in positive sums. The rational signed and probability coefficients take outward relative allowances of $2^{-30}$ in the appropriate directions, the product moves to the next binary64 number outward and each field contribution is rounded out on a grid in units of $10^{-16}$. For the resulting integers every nonempty moment has sum of maximum absolute endpoints over root states below $4.4\cdot10^{15}$, and the empty moment costs less than $3\cdot10^{16}$. All partial differences therefore fit in signed 64 bits since $2047(4.4\cdot10^{15})+3\cdot10^{16}<2^{63}$.

lookup.hpp (`src/lookup.hpp`) assigns colexicographic ordinals through order nine to the common and one-anchor grids, checking image collisions and totals. It stores the other one-anchor and joint indices through order eight. At order nine the other anchor uses a swapping symmetry and the joint index is read directly from the ordered support sequence. For occupied sites $I$ and vacancies $V$, sweep.cpp (`src/sweep.cpp`) evaluates

$$
\sum_{J\subseteq V}(-1)^{|J|}M(I\cup J).
$$

Subtracting reverses the subtrahend endpoints. The low eight bits are six outer sites and both anchors. Three more differences give every one of the 2,048 assignments. The [earlier kernel](../pkg10/ten/src/grid.hpp) compares all legal queries and root statuses. The universal signed-ratio bound permits clipping at ±5. The vector and scalar allowances are respectively $4\cdot10^{-6}$ and $3\cdot10^{-6}$. Use IEEE arithmetic, round to nearest, masked exceptions, contraction disabled and no fast math. A doubtful sign needs either the exact separation test or additional resolution. The final traces have no unresolved cases.

Scalar checks (`src/scalar.hpp`) compare branch values and legality in a different difference order on 26 supports per geometry, 159,744 branches each. Spot checks (`src/spot.py`) use arbitrary-precision lattice marginals on two preselected outer patterns with every compatible second-site choice. All 240 branch tests agree, including 60 impossible cases.

## 4. Maxima, thresholds and integer counts

peaks.hpp (`src/peaks.hpp`) writes each reported interval reaching 0.96 before pruning against the incumbent. Thus the high-row list is independent of the order in which threads update the maximum. peaks.py (`src/peaks.py`) checks uniqueness and inclusion of retained contenders, counts distinct flagged supports, filters old rows and derives lower cutoffs separately for the full and previously open families. Every interval that could attain a maximum is grouped under signed permutations. The [frontier transfer](../a11refit/count.cpp) computes exact event counts on the full ball. An alternate selection (`src/second.py`) and integer diagonal transfer (`src/second.cpp`) check the branch counts and control normalizers. The resulting ratios use rational arithmetic. The second method also checks the largest exception (`proof/exception.log`) to the free-root prediction and the only interval straddling 0.98. Its exact value is $0.980004363035436091\ldots$.

upper.py (`src/upper.py`) classifies every high row, including older support classes, and checks all images on each canonical support. The counts happen to be one representative of each of 202 classes here. Label counts use the actual orbit sizes. The 0.96 and 0.98 cutoffs only select records for study. Feasibility still uses 0 and 1.

## 5. Moving a vacancy

For each high class choose which first-shell vacancy remains. Compute both query branches with just that vacancy and the original outer pins. An occupied replacement adds one extra occupation. A vacant replacement is the difference of these two masses. lift.cpp (`src/lift.cpp`) uses explicit symmetries, binary search in ordered masks and direct inclusion-exclusion. The potentially missing order-ten outer entries are supplied by a sparse transfer (`src/top.cpp`) of exactly 15,235 distinct masks, including cases with the retained first-shell site. The first comparison (`src/lift.py`) uses exact rational endpoints on these integer intervals. Direct marginal counts (`src/moves.py`) also check all replacements of both original maximizers.

For each class and removed site, bound the largest gain for a vacancy by the maximum lower new response minus the upper old response, and the maximum upper new response minus the lower old response. Use the same calculation for an occupied replacement. fine.py (`src/fine.py`) retains every case with an unresolved sign or a chance of attaining the minimum best vacancy gain or least occupied loss. The frontier transfer provides full marginals for both query branches in eight cases. It reconstructs the original response, the deletion and every target in those cases. It checks membership in all previous boxes. This settles four vacant replacements and one deletion. The lower and upper optimizations then coincide exactly, and each possible attainer has an integer recount. The final counts (`proof/fine.log`) supersede the preliminary open entries in the two lift logs. attain.py (`src/attain.py`) checks the two attained changes and one deletion against direct counts on the other diagonal implementation.

These are cross-checks of selected branch counts and of the combinatorics. The entire numerical sweep was performed once per geometry. An independent implementation of every comparison remains a stronger level of verification.

## 6. Fixed destination lists

targets.py (`src/targets.py`) transforms each of 404 cases into all four signed-permutation frames sending the occupied tips to the positive first and second axes. This gives 1,616 checks, with multiplicity. Composing any signed permutation with each of its normalizations yields exactly the same set of four maps, so the test covers all labelled orientations. The pool has 36 outer sites after the two occupied tips are excluded. Only the 29 unused sites can contribute for a given row.

Form two sets for each normalized case. The inner set contains sites with strictly positive lower bound on improvement. The outer set contains sites with positive upper bound. The actual improving set lies between them. For each set system, enumerate every list of size at most three and test intersection with every case. Both give the same two triples and no smaller winners. For the list-invariance variant the tip stabilizer has 13 orbits. The program checks all 8,192 unions, with identical outcomes between the inner and outer tests. It verifies a uniform positive improvement for each triple from the lower endpoints alone. These checks use the initial relocation boxes without requiring the later sign resolutions.

lower.py (`src/lower.py`) requests two direct frontier counts with full marginals for each query branch from explicit coordinates, independent of the moment lookup. Rational arithmetic checks the before and after scores at every target. Exchanging axes supplies the third configuration. Their three pairwise disjoint improving sets give a separate proof that no fixed pair suffices.

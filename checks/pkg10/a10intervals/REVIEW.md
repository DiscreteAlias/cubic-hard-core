# Nine-pin transfer, interval and linear constraints audit

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../../VERIFICATION.md) for current checks.

**Finding.** I found no failed bound or arithmetic counterexample at the nine-pin point. The rounding proof benefits from a quantitative lower bound on the differences multiplied at order ten. I give that bound below. Keep IEEE exceptions masked in the vector code. These clarifications require no changes to the computed intervals.

I read the existing proof, sources and earlier reviews. I used the supplied raw moments through order eight, the earlier low-order enclosures, exact control inputs and budget prefixes. The integer counter adapts the previous transfer review's core. I did not regenerate every raw transfer or repeat the full response sweep.

| Scope | Verification |
|---|---|
| Root and arithmetic (`arithmetic.log`) | Solved both normalization equations, verified weight conversion, all 40 direct endpoint coefficients and arithmetic margins rationally. |
| All lower grid entries (`grid.log`) | 73,407,868 weighted intervals through eight sites, including the empty support. All 365,261,160 binary32 field inputs at orders six through eight pass the sharper allowance or are structural zeros. |
| Complete direct selections (`plan.log`) | Independently reconstructed the jobs, root availability, side patterns and central product counts on both lists, totaling 844,805 ten-site supports. Checked zero structure and range of all 15,304 saved edge boxes. |
| Integer transfer (`integer.log`) | 5,929 requests per field, including the control, 5,606 nine-site sets and 322 ten-site sets. All 44,440 archived order-nine split counts, controls included, agree exactly. |
| Shell (`shell.log`) and other samples (`mixed.log`) | On 418 supports, 141,966 independent physical subset lookups agree with the transition index. Scalar and native field endpoints match on 52,540 positive order-nine and 4,820 positive order-ten tests. There are 17,320 further structural zeros among the independent terms. |
| Weighted samples (`weights.log`) | Exact inclusion in all 8,884 earlier direct intervals, 11,472 inferred intervals and 14,936 newly evaluated direct intervals. The 96 sampled edge boxes reproduced byte for byte. |
| Linear checks (`budget.log`) | All 48 orientations and 32,768 masks per orientation. All 149 budget keys, 7,599 coordinates and 1,538 positive multipliers pass, both with rebuilt comparisons and the archive. |

## Association, including normal range at the second layer

Everything here is per field and per legal root spin. With an independent set required occupied, let $M_J$ denote the joint probability of that root spin and the occupations except the sites in $J$. An omitted site is free. Deletion of a unit-activity occupation proves its conditional probability is at most $1/2$. Conversely, clear its occupied neighbors and insert it. At most $2^6$ vacant-site configurations map to one occupied-site configuration and none has larger weight. The conditional probability is at least $1/65$. This bound includes the initial root state, since a root vacancy costs at least $1/2$.

In two independent copies the covariance is half the mean product of the occupation differences. Across distinct disagreement components, swapping the two copies on one component preserves both weights jointly and cancels that product. Within one component the signs alternate. This gives the parity inequalities under any compatible common pins. Conditioning on all required occupations except $i,j$ gives the simple pair bound. Conditioning in addition on a vacancy at $k$, having freed that site, gives for like parity
$$
 M_\varnothing\le M_k-Q,\qquad
 Q=\frac{(M_{ik}-M_i)(M_{jk}-M_j)}{M_{ijk}-M_{ij}}.
$$
All denominators are positive. The signed mixture is formed after these inequalities.

Write $\delta=2^{-23}$, $f=2^{-24}$ and $a=3\delta/4$. For normalized inputs the prior $2^{-26}$ relative allowance about the stored center, followed by one binary32 conversion, gives error less than $a$ relative to the target. The independent grid check (`grid.cpp`) also verifies this directly.

At order nine, products and divisions on the simple pair terms cost less than $4\delta$ relative error. Each difference in $Q$ subtracts at most half the leading input, so its relative error before subtraction rounding is at most $3a$, and below $4\delta$ afterward. Thus the full quotient has error below $16\delta$, by bounding the two factors $1\pm4\delta$ in its numerator, one in the denominator and two rounding factors. The two $32\delta$ scalings make the leading argument at least the true $M_k$ and the subtracted argument at most $Q$. The difference before rounding is therefore at least the positive target. Final scaling by $1+16\delta$ covers both the last subtraction and its own product rounding. Scaling by $1-16\delta$ covers the simple lower terms. The rounded lower endpoint is at least $(1-21\delta)65^{-10}$, since a simple like-pair product divided by the common mass is at least $65^{-10}$ and some such pair exists.

**Why the order-ten products stay normal.** The occupancy floor directly controls the moments. We also need to bound the two positive parts in the vacancy numerator away from severe cancellation. On any nine-site support, fix any omission $k$. Among the other eight sites choose a like pair $i,j$. Put $A=M_{ik},B=M_{jk},C=M_{ijk}$. Then $M_k\le A/2$, $B\ge C/65$, and the vacancy factors are at least $A/2$ and $B/2$. Hence
$$Q\ge AB/(4C)\ge M_k/130.$$
The corresponding computed upper candidate, including every outward factor, bounds the final order-nine upper endpoint $H_9$ by
$$
\frac{H_9}{M_k}
\le
\left((1+a)(1+32\delta)(1+f)
-\frac{(1-16\delta)(1-32\delta)(1-f)}{130}\right)
(1+f)^2(1+16\delta)
<1-1/160.
$$
The order-ten calculation uses exactly this kind of pair, an eight-site center $\widehat M_k$ and the upper endpoint for the nine-site superset. The deflated leading argument lies below $M_k$, and
$$
\operatorname{fl}\left(\operatorname{fl}((1-4\delta)\widehat M_k)-H_9\right)
\ge M_k\bigl((1-a)(1-4\delta)(1-f)-(1-1/160)\bigr)(1-f)
> M_k/200.
$$
Each of the two vacancy differences is normal even before subtraction rounding. Their product exceeds $(200\cdot65^9)^{-2}>4\cdot2^{-126}$. Simple products of two nine-site lower endpoints are also normal by the preceding lower bound. The smaller orders use larger direct lower bounds.

For the direction of the order-ten upper bound, each positive numerator difference before subtraction rounding is no greater than its exact counterpart. The denominator uses only raw centers, with relative error below $4\delta$. Four remaining rounding factors, two subtractions, a product and a division, give an upper quotient error below $16\delta$. Deflation by $32\delta$ suffices. Inflating the leading upper endpoint by $16\delta$ covers its scaling error. Simple quotients on directed endpoints incur at most the denominator error and two roundings. The final $16\delta$ factors suffice again. Rational checks (`arithmetic.py`) cover the constants for both layers.

The unused six lanes of the 16-wide vector have constant dummy inputs. Some dummy vacancy quotients are $0/0$. The usual masked IEEE invalid-operation exception permits execution and none of these lanes enters the mixture. Use round to nearest with trapping disabled, no fast math and no contraction.

## Transfer and root split

An occupied mask determines its fixed-root moments independently of which larger support requested it. The planning census (`plan.cpp`) removed each site in turn, checked physical independence, sorted and deduplicated the resulting masks, then reconstructed all four diagonal choices. It verifies for every job in every frame that the origin is never required by the mask and is excluded exactly when a root neighbor is required. A free central root separates the central counts equally in number of products, with different weights for the two spins. The following figures include one unpinned control per batch. Product counts are per field.

| Batch | Distinct jobs | Jobs allowing root occupation | Side patterns | Central products | With occupied root |
|---|---:|---:|---:|---:|---:|
| Independent | 5,790,509 | 2,694,740 | 34,395 | 3,254,070,393 | 1,383,080,324 |
| With edges | 27,794 | 18,386 | 4,640 | 20,336,766 | 8,797,078 |

The zero plane has no internal edges and the two open halves have no edges between them. The negative half is reflected and each half may be permuted separately as long as its central mask is transformed too. Within a half, an occupied site excludes its later neighbors. A required site suppresses vacancy. The first twelve marked sites are in a single plane, so no transition there can newly block a later requirement on that plane. This validates the compressed initial states. In the production recurrence a positive path encounters at most $2^{19}+6\cdot106+3$ binary64 rounding factors. The relative error against its computed total is below $2^{-33}$ by positivity. Monomial bounds $2^{-510}$ and total bounds $2^{231}$ leave ample exponent range. The direct coefficients allow $2^{-30}$, followed by outward rounding on the final product and integer floor or ceiling.

The sample (`select.py`) includes all three linked shell peaks, 61 other shell supports, 130 further selected independent supports, 96 selected edge supports and 128 independent supports outside the direct lists. The seed is 298302. This sample gives deterministic checks without statistical extrapolation. The integer counter (`integer.cpp`) reuses the core in the previous transfer audit. Its order within each plane, caching, split enumeration and checked integer arithmetic differ from the binary64 engine. At a terminal of activity $a/b$ it uses weights $b,a$ for vacancy and occupation, retaining $b$ even when occupied neighbors force vacancy. Each half is represented with one to three 64-bit limbs, products with twice that width and checked carries.

The scalar cross-check (`association.cpp`) independently generates the window, its 48 symmetries and physical masks. For each needed submask it finds the least image under those permutations, then locates the corresponding node by binary search. It checks the native lookup and the binary32 endpoints against the scalar pair and vacancy calculations. Each endpoint pair is compared exactly to the integer root count divided by the corresponding full count. Reconstructing the top cells after the first eight differences also checks omission order and blocked root slots. Finally weights.py forms exact weighted sums on common denominators using both signs of the signed coefficients. The earlier grouped independent boxes were unavailable. I regenerated the sampled boxes (`fill.log`) and compared them with exact masses. The complete independent selection has a planning check only.

## Grid and score errors

Low-order weighting (`grid.py`) uses the directed orbit sums through size three and the earlier $2^{-28}$ raw relative allowance at sizes four and five. Streaming higher-order checks (`grid.cpp`) use $2^{-28}$ at six and $2^{-32}$ at seven and eight. Each dyadic multiplier has an exact rational direction. Products of its magnitude and the binary64 significand fit 128 bits. The integer shift rounds according to the sign of the multiplier. For the field centers I compare the exact binary32 number against the whole raw interval after normalization and the $3\delta/4$ allowance.

The maximum sum over the two root states of their respective largest absolute nonempty grid endpoints is $B=3,206,180,403,338,205$. All partial transforms and root sums fit signed 64-bit because $1012B+24\cdot10^{16}<2^{63}$. With largest active upper input $L$, the coefficient error, dot product and scaling error together are below $633L$ grid units before truncation. Both $2+\lfloor2048L\rfloor$ and the fixed shell allowance 1,000 suffice.

For a positive lower probability endpoint, select the denominator by numerator sign. Otherwise a legal branch may use the whole score interval. The global budgets below justify clipping to $[-5,5]$. Accounting for clipping on either side of the threshold, the error per endpoint is bounded by
$$5\max\{(1+f)^2/(1-f)-1,\ (1+f)/(1-f)^2-1\}<8.941\cdot10^{-7}.$$
The additional binary32 response sum costs at most $10f<6\cdot10^{-7}$. This leaves room for rounding the screen threshold in the $4\cdot10^{-6}$ buffer. The scalar recomputation from the endpoints has $3\cdot10^{-6}$ available. An illegal branch has only illegal occupation supersets and exact zero probability endpoints. The sentinel excludes such pairs.

## Root identities, exterior and budgets

I recovered the two starred coefficients by solving $\sum d_i=\sum d_ip_i=\sum w_i p_i=p$. The root value starts $0.17907932766495532523248170993796674788\ldots$ and every $|d_i|\le67w_i$. Independent terminal membership with probabilities $2t/(1+t)$ gives factor $1/(1+t)$ per terminal in an outward union. Restoring the empty-window, empty-contact reference mass gives shared coefficients for every window assignment. The signed cap survives positive grouping by columns or blocked sets. Unit activities through the contacts give the interior and forced-neighbor flips. Given empty window and terminal spins, available contacts are independent fair bits. A contact of outward degree $d$ after earlier contact vacancies has odds in $[2^{-d},1]$ by successively vacating the remaining neighbors in its deletion graph. This proves the touching-set bounds. The nonempty-block probability exceeds 0.99999998466 and the single-contact probability exceeds $72931\cdot2^{-38}$. The linear check (`budget.py`) reconstructs the eligible contacts for each of the window modifications in (14), expands all contact subsets and tests the 15-terminal masks. Each orientation has 27 tight masks, and mixture slack exceeds 47.9870118068 in reference units.

For a direction $s$, favorable pins are occupations on parity $s$ and vacancies on parity $-s$. For an ordered field pair $i,j$ with $s(t_i-t_j)\le0$ on the odd terminals, the probability of a favorable pin in $i$ is at least its probability in $j$ under common pinning. This follows from the covariance sign by varying each terminal activity, with zero activities by continuity. The joint likelihood ratio therefore cannot increase on adding an adverse pin. Within either field, favorable conditioning cannot decrease further favorable probabilities by the same sign rule.

First remove forced vacancies, which preserves the event and can only tighten the budget. A root-only remainder uses the exact root identities. To bound each forward likelihood ratio one can now discard adverse pins, retaining one adverse singleton if no favorable pin remains. The remaining favorable supports are independent. The universal bound in either edge orientation follows by passing from full assignments to the preferred parity assignment, removing adverse occupations first. Complete ratios are maximized there and every event ratio averages complete ratios with denominator weights. The all-even assignment has the empty-window mass. The all-odd assignment has the reference mass.

I reconstructed the 14,180 support orbits through four sites. Inclusion-exclusion on earlier independent prefix counts with relative allowance $2^{-42}$ gives direct comparison bounds for the 15 fields used in the multipliers. To extend a favorable prefix, the denominator field has at least the singleton probability given the initial root status. For the numerator field, a surviving site $y$ with known deletions $A$ has occupation odds at least $t_y/\prod_{z\sim y,\ z\notin A}(1+t_z)$, because further deletions can only improve this elementary lower bound.

* For a last occupation choose a pin of largest infinity norm among occupations. Its outward neighbors along tied axes survive, since all other sites touching those neighbors have larger infinity norm and adjacent vacancies were removed. Exposing their vacancies bounds the last occupation from above.
* For a last vacancy, expose surviving neighbors vacant in a fixed order. Bound each neighbor's odds above by exposing children guaranteed to survive after deleting the neighbor. These include terminals and contacts whose inward neighbors all touch the vacancy. In an event of vacancies alone, a largest-norm choice also protects all contacts and children of strictly larger infinity norm. Known root deletions are excluded. Missing neighbors contribute a factor one. For $v$ distinct vacancy pins one can use the $v$-th largest ordinary ratio among eligible **labelled** sites. The largest-norm and ordinary estimates may use different last pins.

For each candidate prefix of size up to four I extended vacancies first and then occupations, and also permitted the universal bound on any nonempty prefix. This gives a direct minimum over prefix counts. It handles the transition from pure vacancies to mixed pins explicitly. The resulting rational bounds are at most the archived values in all 6,556 key and edge pairs.

For an ordered pair, let $R_{ij}$ bound the ratio of field masses $m_i(E)/m_j(E)$ after including the prescribed root status. For a sign $s$, start with $g_0=sr$ when root spin $r$ is fixed. For a free root use $1/2$ at $s=1$ and $-1/65$ at $s=-1$. With $k$ favorable occupations and $v$ favorable vacancies, the corresponding upper budget on $sD/P$ is $g=g_0+64k/65+v/2$. There are 147 keys below $17/4$ and two universal sign keys at that threshold. For each of these keys the 51 entries of
$$
 gw-sd+\sum_{ij}\mu_{ij}(e_i-R_{ij}e_j)
$$
are nonnegative. The comparison term has nonpositive pairing with the event vector, proving the budget. With the saved multipliers and archived bounds the smallest normalized active slack exceeds 0.0000135178112916 at $(1,0,0,7)$ in field 2. With rebuilt bounds it exceeds 0.0000135178352802. The two universal inequalities give $-3.875483<S<3.570285$ on every positive window event.

## Replay

Use these commands from the review directory. The first checks the mathematical constants, root identities, exterior and budgets using only the nine-pin archive. The second also performs the grid, planning, integer and sample checks.

~~~sh
bash run.sh ../pkg9
bash run.sh ../pkg9 ../seven/scratch ../nine/work
~~~

The extended run uses the retained working tables from the nine-pin replay. Keep the linked lower-order files available, including the order-seven raw levels, the eight-site prefix file, the node, transition, law and extension tables, the raw eighth order, the revised parameter and grid files, and the order-nine direct grid. The order-ten box files are compared if present. The driver (`run.sh`) runs single-threaded in a temporary directory and checks six digests (`sample.sha256`). Use Python 3.11 with NumPy, GCC with C++20, OpenMP, GMP and its C++ headers, and the same x86-64 instruction support as the nine-pin scans. Keep assertions enabled. I tested the short command and each stage of the extended command on retained data. I did not rebuild the full sweep from an empty cache.

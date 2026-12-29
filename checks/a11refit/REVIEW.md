# Ten-pin refit, direct branch and budget review

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

**Finding.** I found no arithmetic or geometric discrepancy in the point, the 149 budget certificates, or the selected responses. The integer recount reproduces the two exact root equations and all nine reported repairs. The refit response for T1 is $0.9997522451366904232804292987\ldots$. The earlier event A has the larger value $0.9997601580580610289076435752\ldots$ at the same point. A is an eight-pin event and lies outside the eleven-site shell problem.

I read the supplied argument, previous reviews and implementations. The new counting and checking programs in this directory use the stated model and archived field and event definitions. The test is at unit activity. The numerical sweeps and combinatorial coverage are separate from this audit.

| Evidence | Result |
|---|---|
| Recount trace (`lattice.log`) and [raw counts (compressed)](../../tables/a11refit/lattice.txt.xz) | 462 rows, 18,853 integer entries. Single-threaded, 954.4 CPU seconds and peak 705,748 KiB. |
| Resolved rational point (`analysis_refit.tsv`) | All 51 unrestricted root splits and empty-window integers agree. Zero-based fields 1 and 2 have signed weights $-0.04652984543875444545\ldots$ and $-0.00013720637884856517\ldots$. |
| Branch arithmetic (`analysis_refit.log`) | 12,160 integers for T1–T9 and controls agree exactly. All 13 old and one new shell near entries agree with the physical events. The nine old failures have 336 images. Five occur among the prior 195 classes. |
| Lower high responses (`lower.log`) | All three nine-site high entries agree with their reported brackets. The direct recheck at prefix 201623 is A. |
| Exterior (`exterior.log`) | 48 orientations with 32,768 masks each. Each orientation gives 27 equalities and mixture slack above 48.44304440104 in reference units. |
| Budget check (`budgets.log`) and per-key ledger (`budgets.tsv`) | 7,599 coordinates and 1,536 positive multipliers. All 6,407 combinations of 149 keys and 43 used edges have bounds no larger than the archived ones. |

The root occupancy lies strictly between 0.17900466119340698937406472664806 and 0.17900466119340698937406472664807. The largest absolute field score is below 66.9900000000080885. For the archived comparisons the minimum normalized active slack exceeds 0.00001349017063636300188. The reconstructed comparisons raise this to more than 0.00001349019462497573497. Both minima occur in field 2 at $(s,r,k,v)=(1,0,0,7)$. The two universal inequalities certify $-3.900461<D/P<3.567304$ on positive events. This slack concerns the linear budgets. It does not measure the distance of a conditional response from one.

The ledger names the rebuilt and archived comparison columns `new` and `old` respectively. Both refer to the **same refit**. For each key the ledger lists the minimizing active field, the minimum normalized slack rounded down, and the number of exact zero coordinates among all fields. The universal keys use $k=v=-1$. Root code 2 means a free root. Field indices start at zero.

## Full-ball integer method

[The counter](count.cpp) orders **all 231 vertices** by increasing $x-y+z$, breaking ties lexicographically. Its edges come from testing the $\ell^1$ distance of every pair. For a terminal of activity $a/b$ in lowest terms I give a vacancy weight $b$ and an occupation weight $a$. Other sites have both weights one. To fix a spin I zero the opposite weight. All five terminal classes are determined from the maximum absolute coordinate and whether a coordinate vanishes. The normalizing factor multiplying the ordinary partition function is the product of terminal denominators.

Before step $i$, bit $j$ marks vertex $i+j$ if any occupied predecessor forbids it. A vacancy shifts the mask right by one. If bit zero is clear, an occupation shifts the mask and inserts all later neighbors. The code checks every such neighbor fits. Consequently every legal assignment follows exactly one path. Paths leading to the same mask have identical continuations, which permits merging by a full mask equality test. The final layer contains only the empty mask. The graph has 510 lattice edges and 18,228,333 layer states. Its largest layer has 364,696 states. The calculation does not factor the ball into two half graphs or use a table of separator masks.

For the occupied-site marginal at $i$, sum the products of the forward weight before $i$ and the backward weight at the destination of each occupation edge. This uses unit occupation weight on the window. An edge removed by the pins contributes zero. With all marginals requested the final reverse total must agree with the forward one, and each pinned marginal must equal zero or the full count as prescribed. Fixed-width unsigned arithmetic uses GMP with checked carries. The product over all sites of the sums of the two weights bounds each count, with fewer than 512 bits for these inputs. There is no inclusion-exclusion or floating-point rounding in this recount.

Requests (`events.py`) take T1–T9 from the table of site coordinates and recover the remaining four old shell near-passes from their physical support masks. The labels A and C denote the two eight-pin parents. P0, P1 and P2 denote the three nine-pin parents in their earlier order. Each request has a free root. Root-conditioned scores can be recovered from the corresponding occupancy marginal. The four extra old near-passes use just the total and the occupied-root marginal.

## Exact arithmetic and cross-checks

The arithmetic (`analysis_refit.py`) solves the two missing signed coefficients exactly. With $Z_i$ the full count, $f_i$ its occupied-root fraction and $p=\sum w_i f_i$, the equations are $\sum d_i=p=\sum d_i f_i$. Subtract the known contributions from both right sides. The determinant $f_1-f_2$ is strictly positive with zero-based indexing. This verifies the root equations for both spins, including the unpinned root response of one. I use a common denominator of all $w_i/Z_i$ and $d_i/Z_i$ to convert a vector of integer branch counts to one rational score. Only after summing the numerator and denominator separately is the quotient taken. The query sign is the parity of its physical lattice site.

The three earlier branch files use, respectively, 190, 70 and 50 rows of 64 integers. The ten control rows occur in all three. For each extra legal site and spin the appropriate marginal or its complement gives the exact four-cell joint table. I compare the archived placements by physical site, spin, orbit membership and rational response bracket. I also exchange the query and extra site in these joint tables, and test an unobserved old query by summing its two states. The comparison masks used by the shell sweeps are decoded independently using the increasing order of occupied support bits. The reported T1 orientation is checked as a member of the T1 orbit.

| Parent events | Extra pin placements | Classes | Labelled comparisons |
|---|---:|---:|---:|
| A and C | 204 | 125 | 4,896 |
| P0–P2 | 300 | 195 | 7,176 |
| T1–T9 | 882 | 733 | 32,448 |

All pass. The separate rotated T1–T5 table also matches in 7,040 integers and 490 placements, which overlap the T1–T9 results. The exchanged-query and root-choice check gives 2,694 classes including the original placements, all passing. These counts overlap other parts of the proof. I do not add them to its coverage totals. Six old mixed near entries reduce precisely to P0, P1 or P2 by deleting a forced vacancy. The other twelve local near entries match directly counted shell events.

The prefix rank check (`rank.cpp`) enumerates the first 201,624 canonical eight-site supports. If a sorted prefix had a lexicographically earlier image, the completed support would also have one, since sorting additional sites cannot move any order statistic to the right. Thus prefix rejection preserves every representative. The correspondence check (`lower.py`) compares the three high nine-site records to the two earlier seven-pin parent tables with a vacancy added. These two older tables are used as inputs to this supplementary check. The row for A has its own fresh integer recount.

## Common exterior and oriented inequality

For each component and each terminal independently put the terminal in $W$ with probability $2t/(1+t)$. Every parameter lies in $[0,1]$. A terminal in the union of outward neighborhoods of occupied contacts supplies mean factor $1/(1+t)$. This is the ordinary sum over that terminal after blockage divided by its unrestricted sum. This identity applies to the union, even when several contacts meet the same terminal. The component coefficient of the common column for $W$ is its subset probability times $\prod(a+b)/Z_i$. Mixing with $w_i$ or $d_i$ therefore reproduces the two arrays for every legal window simultaneously. The component cap passes to every grouped positive column and every conditional blocked-set law by the triangle inequality.

Window configurations compatible with fixed contacts have equal weight. This gives the unit-activity flip identities for both arrays. An empty window and fixed terminal spins leave the surviving contacts as independent fair bits. After any previous contact vacancies the odds of occupying a new contact are the probability of vacating its outward neighbors in the graph with that contact deleted. Each successive vacancy has probability at least $1/2$, so the odds lie between $2^{-d}$ and one for outward degree $d$. Multiplying the resulting vacancy bounds gives the required no-block inequalities on every touching set. For the empty window the reference mass is also the mass of zero occupied contacts. The mass of exactly one occupied contact is obtained by summing the 66 singleton neighborhood factors.

The direct column check (`exterior.py`) derives each eligible contact set in (14) from the lattice. For each oriented mask, form the coefficients of the singleton, pair and triple outward unions as well as the constant. The unaveraged gap is $57-184\sum x_i-144\sum z_i+256\sum H_i$. For each terminal, applying the integer matrix with rows $(2,2)$ and $(2,1)$ to the absent and present union coefficients converts the union index into a subset-of-terminals index. After 15 steps the result is $2^{15}$ times that gap in every column. The code checks the signed integer range. As a separate consistency check it contracts one oriented array against each active field's product law and compares that answer with the direct neighborhood products.

## Arbitrary pins and linear certificates

The budget computation (`budgets.py`) constructs the keys and comparison bounds independently. Direction $s=\pm1$ favors occupations on parity $s$ and vacancies on the other parity. Remove fixed nonroot vacancies adjacent to fixed occupations first. This preserves the event and can only decrease the allowed upper endpoint of $sD/P$. Root-only events are settled by normalization. Otherwise with $k$ favorable occupations and $v$ favorable vacancies the endpoint is

$$
g=g_0+64k/65+v/2.
$$

For a fixed root spin $r$ take $g_0=sr$. For a free root take $g_0=1/2$ when $s=1$ and $-1/65$ when $s=-1$. The 147 subthreshold keys and two universal keys at $17/4$ cover all possible counts.

A directed comparison is forward when $s(t_i-t_j)\le0$ on every odd terminal. Under common pins, heat-bath updates with common uniform random variables preserve the parity order. For an occupation on the preferred parity, being unblocked in the lower configuration implies being unblocked in the upper. For the other parity the implication reverses. The conditional probabilities respect this order by the activity inequalities. Finite convergence follows by deleting and reinserting free occupations, with zero-activity sites kept empty. A further favorable pin in the upper chain also preserves the order by holding that coordinate fixed. Thus the joint likelihood ratio $m_i(E)/m_j(E)$ cannot increase on appending adverse pins, and a favorable pin in the denominator has probability at least its probability given just the root status when all earlier pins are favorable.

It follows that for a forward comparison we may remove adverse pins, except that we retain one if all are adverse. That case is key $(0,0)$, distinct from a root-only event. Remaining favorable sites form an independent support after the forced vacancies were removed. For either orientation there is also a universal bound. A cylinder ratio averages full-assignment ratios with denominator weights. Removing disfavored occupations, then inserting all favored occupations, weakly increases the full-assignment ratio by conditional monotonicity on one coordinate. The even extremum has the mass of the empty window. The odd extremum has the reference mass.

For every forward pair I enumerate all independent supports through size four up to signed permutations, and form the favorable cylinders and adverse singletons by inclusion-exclusion. Root-free counts add the two root spins before division. Directed endpoint ratios use the exact integer normalizers. The baseline prefix inputs are the recorded earlier 15-field binary64 counts with relative allowance $2^{-42}$. All entries are cross-checked for intersection with the separate directed order-zero through order-three tables or the older order-four dyadics with allowance $2^{-28}$. This consistency check does not alone prove the input errors. The earlier prefix procedure uses positive path sums with fewer than 1,024 binary64 rounding factors per path, including the balanced separator sum. Monomials are at least $64^{-102}$ when positive and the total is at most $2^{231}$. Under binary64 round-to-nearest, no contraction and no fast math, that gives the stated allowance. Optional full replay regenerates these prefix inputs with the earlier producer.

For an additional favorable pin the numerator probability is bounded by exposure. A surviving site $y$ with known deletions $A$ has odds at least $t_y/\prod_{z\sim y,\ z\notin A}(1+t_z)$, by exposing its neighbors vacant in succession. Extra deletions only improve this lower estimate.

* For a last occupation choose $x$ of maximum infinity norm among occupations. Each neighbor reached by stepping out along a tied largest coordinate survives. There is no adjacent fixed vacancy and every other site touching that neighbor has strictly larger infinity norm. The odds for $x$ are at most the product of inverse one-plus odds for those neighbors after removing $x$.
* For a last vacancy delete $x$ and expose its neighbors vacant. Bound each neighbor's odds above using the preceding lower estimate for children guaranteed to survive. Terminals survive, as do contacts all of whose inward neighbors are adjacent to $x$. In a pure vacancy event every contact survives and a largest-norm choice of $x$ also protects all children of larger norm. Known root deletions are removed in advance. A neighbor already absent contributes inverse vacancy factor one. The minimum upper bound over all neighbor orders is used.
* In an event with $v$ distinct vacancies some vacancy has ordinary ratio at most the $v$-th largest bound over **labelled** eligible sites. The pure-vacancy largest-norm choice is separate. We can minimize those two upper bounds on the same event even if their selected sites differ.

To extend each prefix, add vacancies first, then occupations. In the proof direction remove the last occupations first, which is always possible by the maximum-norm rule, followed by vacancies. The smaller event remains reduced and any of its geometries is covered by the prefix maximum. The resulting bounds and the archived bounds are tested separately with the same exact multipliers. The vector for each key is

$$
gw-sd+\sum_{ij}\mu_{ij}(e_i-R_{ij}e_j).
$$

Every comparison term pairs nonpositively with the nonnegative event-mass vector. Entrywise nonnegativity therefore proves $gP-sD\ge0$. Dividing each active coordinate by its positive $w_i$ gives a uniform lower bound on slack in score units. Auxiliary coordinates of zero weight need only have nonnegative unnormalized residual.

## Reproduction and limits

Run in a writable Linux directory with Python 3.11, NumPy, Bash and a C++17 compiler. The recount also needs 64-bit GMP and GMPXX. Full prefix replay uses BMI2. Keep assertions enabled.

~~~sh
bash a11refit/run.sh pkg10 saved
bash a11refit/run.sh pkg10 branches
bash a11refit/run.sh pkg10 full
~~~

Saved mode uses the supplied integer recount. Branches regenerates it first. Full additionally builds the earlier prefix producer on inputs derived from the refit geometry. I ran the fresh integer recount and the saved-data arithmetic. I used the earlier 301,140 stored prefix entries and checked their consistency with the other enclosures. I did not rerun that optional producer. This review concerns the specified point and selected event geometry. It does not rerun every low- or high-order transfer, prove completeness of a numerical sweep or settle the unresolved tenth layer.

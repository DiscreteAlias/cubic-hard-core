# The ten-pin refit passes every test with one interior site

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

Finite result · Lunars Research · 27 December 2026

## Statement

Fix the same [rational shared exterior](../pkg10/ten/candidate/weights.txt) used in the previous [partial ten-pin theorem](../pkg10/ten/proof/result.md). The unmodified point has root occupation strictly between 0.179004661193406989374064726648066 and 0.179004661193406989374064726648067. Write $L_i$ for sites at lattice distance $i$ from the origin in $\mathbb Z^3$.

**Computer-assisted theorem at unit activity.** For every support of eleven nonroot sites containing ten members of $L_3$ and one member of $L_1\cup L_2$, the signed response is in $[0,1]$. This includes each nonroot query with ten other fixed spins and the root vacant, occupied or free. It also includes a root query with all eleven spins fixed. Both branches must be legal. The point is common to all assignments and all signed permutations. The [method](METHOD.md) states the test, the invariance argument and the evidence needed for every family.

The computation covered 236,604,316 support orbits and 6,351,492,046,779 comparison classes before overlap subtraction. This corresponds to 304,848,461,854,464 labelled comparisons. Of the support orbits, 236,473,550 were outside the earlier mixed lists. After removing inherited forced-vacancy rows and prior mixed comparisons, the one-interior gain is 4,067,678,760,079 classes.

Combined with the previously established third-shell maximum, **T1 remains the unique maximizing class on the entire tenth-layer family with at most one interior site**, with score strictly between 0.999752245136690423280429 and 0.999752245136690423280430. This statement concerns the current refit. Older levels contain the eight-pin row A, which is larger. Nothing here bounds the as yet unevaluated part of the tenth layer by T1.

## Exact extrema

All decimal intervals in the following two tables are open. Each bound is obtained from exact rational arithmetic on lattice counts. The compressed arithmetic check (`../Lunars-Cubic-One-Interior-Arithmetic.py`) verifies those calculations independently of the interval comparison code. The sweep evidence is required to establish optimality.

### All rows on each domain

| Interior site | Lower endpoint | Upper endpoint | Maximizing classes | Labels |
|---|---:|---:|---:|---:|
| First shell | 0.996362953481694003724804896568430129 | 0.996362953481694003724804896568430130 | 1 | 48 |
| Axial second shell | 0.998275905475771939162230730702182273 | 0.998275905475771939162230730702182274 | 2 | 48 |
| Diagonal second shell | 0.986703666356137459416092279050809402 | 0.986703666356137459416092279050809403 | 1 | 48 |

| Geometry | Query | Root | Occupied pins | Vacant pins | Labels |
|---|---|---|---|---|---:|
| First shell  | (-1,-1,-1) | free | (0,0,3), (0,3,0) | (-3,0,0), (-1,0,2), (0,-3,0), (0,0,-3), (0,1,0), (0,2,1), (1,0,2), (1,2,0) | 48 |
| Axial second shell 1 | (-2,-1,0) | free | (0,3,0), (3,0,0) | (-3,0,0), (-1,-2,0), (0,2,-1), (0,2,0), (0,2,1), (2,0,-1), (2,0,1), (2,1,0) | 24 |
| Axial second shell 2 | (-2,-1,0) | free | (0,3,0), (3,0,0) | (-3,0,0), (-1,-2,0), (0,2,-1), (0,2,1), (2,0,-1), (2,0,0), (2,0,1), (2,1,0) | 24 |
| Diagonal second shell  | (-2,-1,0) | free | (3,0,0) | (-3,0,0), (-1,-2,0), (1,1,-1), (1,1,0), (1,2,0), (2,-1,0), (2,0,-1), (2,0,1), (2,1,0) | 48 |

In the axial case two distinct classes tie. Each contains a vacancy forced by a different fixed occupation. Deleting that vacancy gives the same lower-level event. The diagonal full maximum lies on an earlier substitution support. The membership check (`proof/origin.log`) also identifies earlier support lists, with digests checked against the archived numerical batches.

### Previously open rows only

Here remove rows proved in the previous ten-pin package, including the forced-vacancy reduction, two-substitution supports and dispersed tests. Removing the two further geometric families from this definition would give the same maxima. The first additional family has zero response. The other requires at least two interior sites.

| Interior site | Lower endpoint | Upper endpoint | Maximizing classes | Labels |
|---|---:|---:|---:|---:|
| First shell | 0.996362953481694003724804896568430129 | 0.996362953481694003724804896568430130 | 1 | 48 |
| Axial second shell | 0.984098885287068227319422253148573671 | 0.984098885287068227319422253148573672 | 1 | 48 |
| Diagonal second shell | 0.985507101005554172558455712294416503 | 0.985507101005554172558455712294416504 | 1 | 24 |

| Geometry | Query | Root | Occupied pins | Vacant pins | Labels |
|---|---|---|---|---|---:|
| First shell  | (-1,-1,-1) | free | (0,0,3), (0,3,0) | (-3,0,0), (-1,0,2), (0,-3,0), (0,0,-3), (0,1,0), (0,2,1), (1,0,2), (1,2,0) | 48 |
| Axial second shell  | (-1,-1,-1) | free | (0,0,3) | (-3,0,0), (-1,0,2), (0,-3,0), (0,-1,2), (0,0,-3), (0,1,2), (0,2,0), (1,0,2), (1,2,0) | 48 |
| Diagonal second shell  | (-2,-1,0) | free | (3,0,0) | (-3,0,0), (-1,-2,0), (1,1,-1), (1,1,0), (1,1,1), (2,-1,0), (2,0,-1), (2,0,1), (2,1,0) | 24 |

The first-shell maximum is attained on a genuinely new support. It is higher than either new second-shell maximum. The first three older peak families with their first-shell extensions reach only 0.994077862683056947 when rounded down to 18 decimal places. The one-interior sweep was needed to identify the actual worst row.

The two second-shell scans record every upper endpoint reaching 0.98 before discarding rows that cannot be globally extremal. The axial analysis (`proof/focus2.log`) and the diagonal analysis (`proof/focus3.log`) remove earlier coverage and compare the remaining rows. The distinct-orbit threshold calculation gives the following checked trace (`proof/high.log`). Each support is represented once but may carry multiple rows in a single response orbit. Exactly 20 previously open axial classes (912 labels) and 30 previously open diagonal classes (1,296 labels) exceed 0.98. Just one surviving diagonal interval straddles the auxiliary threshold. Both integer transfers give 0.979999022975366416… (`proof/threshold.log`) for that class, so it falls below the cutoff.

~~~text
domain 2 reported support-assignment rows 8848 new 20 new orbits 20
strictly above 0.98 20 orbits 912 labels undecided at this threshold 0
minimum lower endpoint above threshold (floor) 0.980016897222518
additional exact cutoff check ('0.979999022975366416', '0.979999022975366417') orbit size 48
domain 3 reported support-assignment rows 219 new 31 new orbits 31
strictly above 0.98 30 orbits 1296 labels undecided at this threshold 0
minimum lower endpoint above threshold (floor) 0.980157273611545
PASS secondary threshold census
~~~

The first-shell leader (`proof/leader1.log`), both axial leaders (`proof/leader2.log`) and [the diagonal leaders](proof/leader3.log) were evaluated by an integral transfer over the 231 vertices. A separate diagonal transfer gives matching counts for the first (`proof/second1.log`), axial (`proof/second2.log`) and diagonal (`proof/second3.log`) families. Both methods are applied to the additional finalists in the second-shell analyses. The exact counters use common field parameters. All computations of a maximum depend on the interval sweep for excluding the other rows.

## Disjoint tenth-layer coverage

| Family | Classes | Labelled comparisons |
|---|---:|---:|
| Prior proof | 107,243,549,986,019 | 5,147,048,274,766,646 |
| First shell | 1,391,133,888,536 | 66,767,564,046,336 |
| Axial second shell | 782,221,819,083 | 37,543,132,235,712 |
| Diagonal second shell | 1,894,323,052,460 | 90,922,871,651,328 |
| Additional separated queries outside the sweeps | 78,039,524,890 | 3,744,157,006,344 |
| Additional isolated first-shell pins | 63,790,234,701 | 3,061,364,847,018 |
| **Covered** | **111,453,058,505,689** | **5,349,087,364,553,384** |
| Outside the proof | 32,450,264,846,516 | 1,557,423,544,047,348 |
| Entire tenth layer | 143,903,323,352,205 | 6,906,510,908,600,732 |

The reconciliation (`proof/reconcile.log`) gives 77.44995453156171% of classes. The net gain is 4,209,508,519,670 classes and 202,039,089,786,738 labels. The extra separated family alone adds 84,194,816,951 classes over the old proof. The new sweeps absorb 6,155,292,061 of them. A separated query has no path to an unblocked exterior contact, so its component contributes the same conditional factor in every field. An eligible isolated pin contributes the same one-half factor to both branches. The [geometry review](../a11geo/REVIEW.md) gives two counts of each new reduction and the precise overlap subtractions.

## Challenges to the original claims

Three reviewers had the prior claims and source materials. They used complementary checks. No counterexample was found in those scopes.

- [Refit review](../a11refit/REVIEW.md). A new integer computation recovered 12,160 entries for T1 through T9 and controls, both earlier tables, the 51 root splits and the empty-window counts. All 149 keys and 7,599 budget coordinates passed, as did the common exterior tests over 48 orientations. The earlier prefix inputs were checked against separate enclosures.
- [Geometry review](../a11geo/REVIEW.md). The original 515,748 mixed supports, all 63 shell profiles and structural zeros matched. The review also exercised kernels on synthetic data and the distinguished responses on exact archived tables.
- [Mixture review](../a11hull/REVIEW.md). A second counting method matched 7,220 integers. Each of the nine distinguished rows excludes the joint convex hull of the six earlier points. The largest shell response at the ninth point is the minimum possible joint-hull maximum. Separately, at the refit two explicit nonzero minors (`proof/span.log`) show that the probability array and the signed array each lie outside the corresponding old linear span. Linear independence of this candidate alone would not exclude another feasible point in those spans.

For independent probability and signed mixtures with matched root normalization, consider the maximum on the 199 selected tenth-layer classes and older tests A and U. The review proves the following classification. Every row allows any subset of the other 18 coefficient caps. The rightmost column requires A and U to pass and minimizes the maximum over the 199. All entries are rounded down to 18 decimal places.

| Zero-based bounds present | Minimum maximum on all selected tests | Conditional minimum on the 199 |
|---|---:|---:|
| Neither | 1.000086892201487476 | 1.000463391519682669 |
| Lower on 6 only | 1.000296155462567442 | 1.000997231291862187 |
| Upper on 5 only | 1.000622481943223506 | 1.001315472245326189 |
| Both | 1.000642529933265038 | 1.001328053742579458 |

The 199 alone can all pass even with all twenty caps. A and U matter. In particular the larger mixture obstruction does not follow from the nine joint-hull exclusions alone. The [review](../a11hull/REVIEW.md) specifies all tests, proves uniqueness and includes conditional witnesses and the alternate U and T2 obstruction.

## Limits and next choice

Unrestricted feasibility through ten pins remains open. All still-uncovered supports have at least two interior sites and at least one third-shell site. The previous [profile table](../pkg10/ten/proof/remaining.tsv) suggests testing the two-first-shell case next. Its 51,009,694 residual support orbits before the two new reductions use only odd sites. A pair of first-shell sites is either opposite or perpendicular. The third-shell and one-anchor tables can be reused in principle. This is a recommendation, with no claim that the method already certifies those supports.

No independent replay of every earlier numerical comparison was performed. The new sweeps are computer-assisted. There is no new infinite-volume threshold or proof of strong spatial mixing at activity one. The earlier 0.97770048 figure is unchanged. See the replay guide (`../README.md`) for scope and dependencies.

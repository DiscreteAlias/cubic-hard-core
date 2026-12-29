# One first-shell site and one second-shell site

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

Lunars Research · Computer-assisted result · 27 December 2026

## The mixed-pair theorem

Fix the [current exterior](candidate/weights.txt) at unit activity. In the radius-three window in the cubic lattice choose one site $a$ from shell one, one site $b$ from shell two and nine sites from shell three. Query one of the eleven sites with all others fixed and root vacant, occupied or free. Also allow querying the root with all eleven sites fixed. Compare only legal branches. For the signed and probability masses of the [method](METHOD.md), all these comparisons satisfy
$$
0\le (-1)^{\lVert q\rVert_1}\left(\frac{D(E,q=1)}{P(E,q=1)}-\frac{D(E,q=0)}{P(E,q=0)}\right)<1.
$$
A class means an orbit under all signed coordinate permutations. A support specifies the sites before assigning a query or spins. A new comparison is outside all earlier numerical and structural coverage. The following maxima are truncated, with 36-place rational enclosures in the linked logs.

| Pair | a | b | Support orbits | Full maximum | New maximum |
|---|---:|---:|---:|---:|---:|
| [Axial, adjacent](proof/peaks2.log) | −e₁ | −2e₁ | 20,418,896 | 0.993803982385392709 | 0.982766442405837259 |
| [Diagonal, adjacent](proof/peaks3.log) | −e₁ | −e₁−e₂ | 81,577,716 | 0.986981379748711397 | 0.985181319510112195 |
| [Axial, opposite](proof/peaks4.log) | e₁ | −2e₁ | 20,418,896 | 0.985584438152463827 | 0.977603438874357996 |
| [Axial, perpendicular](proof/peaks5.log) | −e₂ | −2e₁ | 81,577,716 | 0.993803982385392709 | 0.981587216512150763 |
| [Diagonal, opposite side](proof/peaks6.log) | e₁ | −e₁−e₂ | 81,577,716 | 0.976024566562113995 | 0.973664861341859470 |
| [Diagonal, off plane](proof/peaks7.log) | −e₃ | −e₁−e₂ | 81,517,240 | 0.978722344456794159 | 0.977987451624735035 |

The [combined exact calculation](proof/joint.log) gives the following results.

- The full maximum is strictly between 0.993803982385392709592501081395451017 and 0.993803982385392709592501081395451018. It has 2 classes and 48 labelled images.
- The new maximum is strictly between 0.985181319510112195618716896612344634 and 0.985181319510112195618716896612344635. It has 1 class and 48 labelled images.

The two maximizing axial classes have the same free root and query $(-2,-1,0)$. Occupy $(0,3,0),(3,0,0)$ and fix the common vacancies
$$
(-3,0,0),\ (-1,-2,0),\ (0,1,0),\ (1,2,0),\ (2,0,-1),\ (2,0,1),\ (2,1,0).
$$
Add either $(0,2,0)$ or $(2,0,0)$ vacant. The two events are identical after deleting their respective redundant vacancy, and the full integer branch vectors agree. The same pairing (`proof/fibers.log`) holds for all 61 classes above 0.99 in each of the adjacent and perpendicular axial geometries. Each reduced event has a free root, two perpendicular occupied tips, and a first-shell vacancy pointing toward one of them.

The winning new event is in the adjacent diagonal family. Use a free root and query $(-1,-1,-1)$. Occupy $(0,0,3)$ and leave vacant
$$
(-3,0,0),\ (-1,0,2),\ (0,-3,0),\ (0,0,-3),\ (0,0,1),\ (0,1,1),\ (0,1,2),\ (0,2,1),\ (1,0,2).
$$

## A fixed diagonal site changes the extremal question

In the first displayed representative above replace the extra axial vacancy by $(1,1,0)$. This gives the adjacent diagonal full maximum, 0.986981379748711397… . The earlier [one-interior calculation](../one/RESULT.md) allows one diagonal second-shell site and ten third-shell sites. Its maximum is 0.986703666356137459… . The strict difference (`proof/diagonal.log`) exceeds 0.00027771339257. Even reoptimizing all remaining sites, spins and the query in that earlier family cannot match the adjacent mixed example. This comparison uses the earlier exhaustive certificate and rechecks the paired integer counts for the two winners.

## High scores and one-site moves

A comparison is unforced here if no fixed nonroot vacancy borders a fixed occupation in both branches. The [census](proof/validate.log) includes old cases as well as new ones. Exactly 135 such classes (5,880 images) reach $49/50$, including 86 new classes (3,984 images). All have free root, a third-shell query, two vacant inner sites and either one or two occupied axial tips. The cutoff was chosen after examining early adjacent results. We inferred the following prescription on new adjacent cases and tested it on the remaining geometries. It also passes the older unforced cases.

Normalize $q$ by **any** signed permutation making its coordinates nonnegative and nonincreasing. Every such frame must work, including reflections. A move releases $a$ or $b$ and fixes a new spin at one unused third-shell site. Every trial starts from the same original event. Keep the query, root status and other pins unchanged. We require a strict increase and allow redundant target pins. All these target events belong to earlier one-interior families.

| Query | Occupied tips | Classes | Release | Destination spin | Try |
|---|---:|---:|---|---|---|
| $(1,1,1)$ | 1 | 36 | $b$ | occupied | $A$ |
| $(2,1,0)$ | 1 | 24 | $a$ | vacant | $V$ |
| $(2,1,0)$ | 2 | 75 | $b$ | vacant | $V$ |

$$
A=\{(-3,0,0),(0,-3,0),(0,0,-3)\},
$$
$$
V=\{(-2,-1,0),(-2,0,-1),(-2,0,1),(-2,1,0),(-1,-1,-1),(-1,-1,1),(-1,0,-2),(-1,0,2)\}.
$$

The best permitted move gains more than 0.00122560 in every case. The test of all frames (`proof/targets.log`) includes 414 frames with multiplicity. Every listed site $y$ satisfies $q\cdot y\le -2$ for its query. A common list valid in every query-normalized frame must contain all eleven under this prescription. Each is the unique possible improvement in some frame, even allowing all unused third-shell sites. For 20 classes, neither source permits an improving single vacancy move at any destination. The new subset (`proof/rule.log`), full unforced subset (`proof/unforced.log`), component tests (`proof/motion.log`) and integer checks (`proof/border.log`) record the details.

Of the 15,660 possible single moves on one representative per class, 1,257 improve and 14,403 decrease the score. The raw interval of one class crossed 0.98. Two integer counts give 0.980003375058456797… . They also settle the only move with overlapping refined bounds, giving a gain of 0.000001122487905053… . The minimum lists below can be verified without using this last sign.

### Shortest common lists when the source and spin are free

Allow the release and spin to vary. Require the same menu to work across all 135 classes and every query-normalized orientation. One move now specifies the entire triple of release, spin and destination. The minimum number of moves is **eight**. One optimal list follows. Each site in the last column is a separate trial.

| Release | New spin | Destinations |
|---|---|---|
| $b$ | occupied | $(-3,0,0), (0,-3,0), (0,0,-3)$ |
| $a$ | vacant | $(-2,-1,0),(-2,0,-1),(-2,0,1)$ |
| $b$ | vacant | $(-1,-1,-1),(0,-2,-1)$ |

The list calculation (`proof/shortlist.log`) forces five of these moves individually. These are the three occupations and the vacancies at $(-2,0,\pm1)$ in the second row. Only 41 other moves can help. The five alone fail. All 41 single additions and all 820 pairs of additions fail. Of 10,660 three-element additions, exactly 36 work. This enumeration uses possible improvements for necessity and certain improvements for sufficiency.

If the cost is the number of distinct destinations, with both release choices and both spins allowed at each site, the minimum is **six**. There are two optimal sets. The six sites in the first two rows suffice in this version. Both displayed constructions give a gain above 0.00052564 in every case. The minima depend on the common-list convention. These tests do not establish a general monotonicity theorem for outward movement.


## A simultaneous vacancy improvement

Take the free root, query $(1,1,1)$ and occupy $(0,-3,0)$. The two inner vacancies are $(-1,0,0)$ and $(-2,0,0)$. Fix seven other vacancies at
$$
(-2,-1,0),\ (-1,-2,0),\ (0,-2,-1),\ (0,0,3),\ (0,3,0),\ (1,-2,0),\ (3,0,0).
$$
The score is 0.982141075465150744… . Move one or both of the interior pins to unused third-shell sites without changing any other data. The single-site check (`proof/block.log`) uses exact marginal counts. The joint check (`proof/simultaneous.log`) uses intervals for all 1,624 assignments and both exact transfers at all unresolved or maximizing candidates.

| Change | Improvements | Best response, truncated |
|---|---:|---:|
| First-shell pin to vacancy | 0 of 29 | 0.981886423426510635 |
| Second-shell pin to vacancy | 0 of 29 | 0.975959553888065748 |
| First-shell pin to occupation | 1 of 29 | 0.986782085301725674 |
| Second-shell pin to occupation | 1 of 29 | 0.993801832498894150 |
| Two vacancies | 2 of 406 | 0.982987779542075105 |
| One of each spin | 19 of 812 | 0.994969093927502535 |
| Two occupations | 0 of 406 | 0.958153808493216436 |

The only improving single occupation is $(-3,0,0)$ for either source. The successful pairs of vacancies use $(0,-2,1)$ with either $(-2,0,-1)$ or $(-1,-1,-1)$. The latter gives the maximum. Thus choosing the better of two single-site vacancy moves does not suffice in general. This example alone gives no guarantee for simultaneous moves.

## Disjoint coverage

| Geometry | Gross classes | Old or forced | Further zeros | Further isolated | New classes |
|---|---:|---:|---:|---:|---:|
| Axial, adjacent | 355,968,750,819 | 275,546,769,302 | 232,202,578 | 771,331,160 | 79,418,447,779 |
| Diagonal, adjacent | 1,480,256,036,136 | 1,116,757,695,736 | 1,262,128,150 | 3,963,501,386 | 358,272,710,864 |
| Axial, opposite | 423,177,022,345 | 226,902,758,090 | 393,430,831 | 1,877,588,058 | 194,003,245,366 |
| Axial, perpendicular | 1,692,514,443,236 | 907,530,947,988 | 1,396,394,056 | 6,760,108,778 | 776,826,992,414 |
| Diagonal, opposite side | 1,790,885,983,192 | 856,827,197,144 | 1,963,691,438 | 8,561,211,484 | 923,533,883,126 |
| Diagonal, off plane | 1,790,703,996,248 | 856,736,554,960 | 1,490,415,166 | 5,625,433,186 | 926,851,592,936 |
| All | 7,533,506,231,976 | 4,240,301,923,220 | 6,738,262,219 | 27,559,174,052 | 3,258,906,872,485 |

| Coverage | Comparison classes | Labelled comparisons |
|---|---:|---:|
| New | 3,258,906,872,485 | 156,414,283,775,940 |
| Covered | 116,433,310,040,844 | 5,588,111,072,704,102 |
| Open | 27,470,013,311,361 | 1,318,399,835,896,630 |
| Total | 143,903,323,352,205 | 6,906,510,908,600,732 |

The [full reconciliation](proof/reconcile.log) counts 367,088,180 support orbits. It starts at the previous checkpoint (`../five/RESULT.md`). The two adjacent cases (`proof/adjacent.log`) alone add 437,691,158,643 classes. The movement tests add no credit. Coverage reaches 80.910786% of the tenth layer. Among supports with exactly two interior sites the only remaining profile has two second-shell sites and nine third-shell sites.

The [earlier third-shell maximum T1](../pkg10/ten/proof/result.md), 0.999752245136690423… , stays strictly larger than all scores in this profile. This settles the stated finite subfamily for the fixed point. It does not establish feasibility of the full tenth layer, an unrestricted linear-program optimum, strong spatial mixing at activity one, or a new activity bound. The main exclusions use an exhaustive interval calculation. Independent counting methods cover the geometry, selected samples and extremizers. No second exhaustive numerical implementation is claimed.

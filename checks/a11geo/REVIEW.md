# Independent review of the ten-pin geometry and two additional reductions

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

I found no counterexample to the archived partial theorem. I verified all claimed support families, incidence counts and structural zero counters for the complete shell and three credited mixed groups. I also checked the response kernels on synthetic grids and reconstructed the nine distinguished responses from archived integers. I had access to the archived source, proofs and results. My review does not independently certify every nonzero numerical response.

**Two extra disjoint families pass at the refit.** They add 147,985,051,652 classes and 7,100,899,096,518 labelled comparisons to the archived theorem. Together with its earlier 107,243,549,986,019 classes this covers 107,391,535,037,671 of 143,903,323,352,205 classes, or about 74.62756%. This statement assumes the archived nine-pin and partial ten-pin conclusions. It does not require a continuation sweep.

| Extra family after prior subtraction | Classes | Labels |
|---|---:|---:|
| Query separated from the exterior | 84,194,816,951 | 4,039,534,249,500 |
| Redundant isolated first-shell pin, open third-shell query | 63,790,234,701 | 3,061,364,847,018 |
| Total extra | 147,985,051,652 | 7,100,899,096,518 |

The one-interior-site breakdown (`increment.tsv`) and conditional unions (`with-isolation.tsv`) give the exact increments if further entire domains pass. The row marked “none” in the latter uses the two reductions above and no new numerical assumption. Rows marked with one or more domain numbers are conditional on passing every remaining comparison in those domains. A separate table (`union.tsv`) omits the isolated-pin increment.

## Checking the original coverage

Use the 62 nonroot sites, the 48 signed permutations and the usual parity sign. A support consists of eleven nonroot sites, one of which is the query unless the root is the query. Status 0, 1, 2 or 3 means respectively vacant root, occupied root, free root or root query. An ordinary occupied query furnishes the other spin by deleting that occupation. This counts each legally flippable pair once. A root query requires all first-shell sites in the support vacant. A free root permits every nonroot comparison legal with a vacant root.

A fixed nonroot vacancy adjacent to a **fixed** occupation is forced in both branches. Deleting that vacancy preserves both events exactly and reduces the support size. The occupied root qualifies when fixed. A query in either location cannot serve as the fixed occupation. A legal nonroot query cannot itself be a neighbor of any fixed occupation. The root-query case leaves at least one other pin, so this reduction cannot reach the omitted unconditioned equality. I call rows with no such deletable vacancy *retained*.

The census (`census.cpp`) uses conjugacy classes of the group. For each symmetry, it enumerates invariant second-shell supports $Y$ modulo all commuting symmetries and restores each orbit's multiplicity. Select an invariant subset $X\subseteq Y$ of occupied pins. For the full legal count distinguish an occupied query, and on either odd shell allow any vacant cycle and every occupied cycle avoiding $N(X)$. For the retained count distinguish a **vacant** query for the same pair. Exclude odd cycles meeting $N(X)$ and forbid fixed occupations on any odd cycle meeting $N(Y)$. A cycle of length $d$ with $m$ permitted spins contributes $1+mt^d$. Mark a single fixed site in the required spin, including as appropriate an even site in $X$ or $Y\setminus X$. Restrict first-shell choices for an occupied root or root query. For an occupied root all retained comparisons have zero first-shell sites. A root query permits first-shell vacancies.

This reproduces all 63 distance cells (`profile.log`) exactly. The group sums (`census.log`) give 10,598,260,839 supports, 143,903,323,352,205 legal classes, 106,340,757,491,630 inherited classes and 37,562,565,860,575 retained classes. The multiplicities of the four-status forced counts across all 48 group elements also agree with the archive, allowing for the different group ordering.

The mask check (`masks.cpp`) evaluates all 48 images of **every** shell mask emitted by the archive at orders zero through eleven. Masks within each order increase strictly in lexicographic tuple order and each is first in its orbit. The sums of orbit lengths are the binomial coefficients, establishing completeness independently of the archive's rejection rule. At order eleven the 25,107,562 orbits comprise 1,203,322,288 labels. The record (`masks.log`) includes all lower orders.

For substitutions I twice took the one-change neighborhood of the current set of support orbits, starting with the nine supports from the numbered event table. This gives exactly the two-change ball because the group preserves the one-change relation. For the dispersed list I generated every canonical eight-site prefix independently, appending a site only after comparing the full resulting mask with all 48 images. This recovers both recorded strides. A separate sampler (`sample.py`) recreates the random labels. Finally I canonicalized all interior eleven-subsets and all completions of the six nearest neighbors. After set differences the mixed lists have 180,263, 198,077 and 137,408 orbits. Their sorted little-endian masks match all seven archived batch hashes. They are pairwise disjoint and contain no pure-shell support.

[The mixed search](mixed.cpp) treats each generated support under its actual stabilizer. Choose any independent union of occupied cycles. All other sites of the support are initially vacant. A nonroot query must be a fixed site among these vacancies and avoid occupied neighbors. For each status, remove the entire support and all blocked neighbors. Begin at all third-shell sites with an unblocked fourth-shell contact, grow through the remaining vertices, and include the immediate boundary of the resulting set. A permissible query misses this closure exactly when restoring the query cannot connect it to the exterior. For a root query test the root against the vacant-root closure. The flood for a free root permits the root unless blocked. Excluding all assignments having a fixed vacancy adjacent to an occupation gives the retained counts. Identity counts scale by the support orbit length and stabilizer averages give classes.

The results (`mixed.log`) reproduce the earlier full and retained incidence counts and every direct batch's structural zero counts. Reconciliation (`reconcile.log`) checks the mask hashes, support counts, zero counts and all prior subtractions by distance. This independently checks the geometry of the numerical sweep, including all mixed direct batches.

## Extending coverage by separation

Once fixed pins and blocked neighbors are removed, a residual query component with no open fourth-shell contact lies entirely among unit-activity vertices. Its two partition factors are field-independent. They multiply every positive and signed branch mass by the same respective factors, so the two ratios are equal. The response is exactly zero at every such row for the common field mixture. A fourth-shell contact that survives has an available fifth-shell neighbor since the pins cannot reach that shell. No claim about cancellations at connected queries is needed.

I adapted two earlier component counters in retained.py and second.py. They grow the invariant query component, branch on vacancies and blocking occupations on its frontier, and impose all fourth-shell blocking requirements as the component grows. The first works with individual cycle representatives and tests the vacancy option before blockers. It forbids first-shell vacancies as well as occupations for an occupied root. The other works on full vertex masks, selects blockers first, and removes the neighbors of every fixed occupation from all pin choices. Every new vacancy also excludes its neighbors from occupied choices. Its replacement completion routine branches on absent, vacant and occupied states of a remaining even cycle with a live conflict. Once none remain the independent cycle factors apply. Both counts agree (`retained.log`) by status and component size (`second.log`). These are adaptations of earlier searches with a common component-growth idea.

The retained total is 85,546,098,717 separated classes and 4,104,367,799,840 labels. Subtract 1,331,874,698 classes and 63,915,145,364 labels in the complete shell, and 19,407,068 classes and 918,404,976 labels on the three earlier mixed lists. The result is the first extra row of the table above.

## A separate pin-deletion family

Use only retained tests with a vacant root, exactly one first-shell site $v$, at least one second-shell site, and a third-shell query $q$ with at least one unblocked fourth-shell neighbor. Require each of the five second-shell neighbors of $v$ to be pinned vacant or blocked by a fixed occupation **other than** $v$.

After removing the pin at $v$, the root is vacant and all five other neighbors of $v$ are still excluded. The query is nonadjacent to $v$. Thus $v$ is an isolated unit-activity site in both query branches. Either value of its pin multiplies the unpinned branch mass by $1/2$ in every field. This cancels in both signed-to-positive ratios. The remaining ten-site support was checked through nine pins. The original query has an open contact, so this family is disjoint from the separated-query increment. Every support has at least two interior sites, hence it also avoids all three one-interior-site domains.

One count (`isolation.cpp`) fixes $v=(-1,0,0)$ and averages over its eight symmetries. Choose invariant fixed occupations $X$ on the second shell outside $N(v)$ and $B$ on the third shell outside $N(X)$. The set $R$ of neighbors of $v$ on the second shell not blocked by $B$ must be pinned vacant. If $R$ is empty allow either spin at $v$, otherwise only vacancy. Remove these mandatory vertices and all neighbors of $X\cup B$ from the remaining second and third shells. Mark a fixed third-shell site with an open contact as the query. Complete the remaining vacancies by an ordinary cycle polynomial. Subtract the cases with no second-shell site.

The second count (`isocheck.cpp`) starts with the second-shell support $Y$. Its vacant-completion polynomial sums over all $X\subseteq Y$ avoiding $N(v)\cup N(q)$, with third-shell cycles avoiding $N(X)$ and excluding the fixed query $q$. For each neighbor of $v$ outside $Y$ require an occupied third-shell neighbor. Use inclusion-exclusion over missed requirements. Independently require at least one of $q$'s outward gates to be open by the union formula over nonempty gate subsets. Only third-shell cycles avoiding $N(Y)$ and all forbidden occupations can carry an occupied spin. Such a cycle of length $d$ changes its previous vacant-only factor by the truncated series $(1+2t^d)/(1+t^d)$. This multiplier is independent of $X$ because $X\subseteq Y$. Both counts (`isolation.log`) match (`isocheck.log`) for each of the eight symmetries, with and without second-shell sites.

The eligible family has 63,792,436,345 classes and 3,061,469,584,914 labels. Two support calculations agree on earlier overlaps (`overlap.log`), respectively 317,164 and 1,884,480 classes from substitutions and dispersed tests. The earlier interior groups contribute zero. This leaves the second extra row in the opening table.

## The three one-interior-site domains

[The path search](disconnect.cpp) checks the full shell and the three cases of ten third-shell sites and one specified interior type. First fix the interior site up to symmetry, then fix the query up to its stabilizer, then average over the subgroup fixing both. Enumerate the interior pin and root conditions. All remaining potential pins are third-shell sites, which are mutually nonadjacent. Under a partial choice, find a shortest path from the query to an open fourth-shell neighbor when all undecided pins are absent. Any separating completion destroys that path. Partition completions by the first eligible destroying action, a vacancy on the path or an occupation on or next to it, including neighbors of its last gate. Forbid earlier actions in later branches. Choose whole cycles with their full pin cost. If no path survives, use the remaining independent cycle polynomial. The [counts](disconnect.log) give both full and retained results separately for each status. The pure-shell totals reproduce both archived numerical sweeps.

Each row below excludes prior mixed supports and inherited forced vacancies.

| Type | Interior representative | New support orbits | Remaining classes | Separated among these | Classes needing further proof |
|---|---|---:|---:|---:|---:|
| 1 | $(-1,0,0)$ | 59,138,458 | 1,391,133,888,536 | 3,875,095,819 | 1,387,258,792,717 |
| 2 | $(-2,0,0)$ | 59,134,889 | 782,221,819,083 | 523,102,392 | 781,698,716,691 |
| 3 | $(-1,-1,0)$ | 118,200,203 | 1,894,323,052,460 | 1,757,093,850 | 1,892,565,958,610 |

The detailed table (`increment.tsv`) also gives labelled counts before and after each subtraction. The original mixed lists intersect types 1, 2 and 3 on 31,926, 35,495 and 63,345 supports respectively. Their retained separated overlaps are 1,268,158, 715,868 and 1,495,404 classes. Crediting the above domains in full would require actually settling their final column.

## Numerical checks and limits

The event script (`events.py`) solves the two unknown signed coefficients from the root equalities, independently reconstructs both points' exact nine responses and checks the geometry and intervals of all logged shell failures. It requires exactly nine old failures and the candidate's unique high shell event. I verified all 882 extra placements, 733 orbits and 32,448 labels from the archived integer tables. The old link checker tests containment of the nine failures in the decoded failure set. For the stronger equality claim the additional check (`events.log`) explicitly requires equality. The supplied data pass.

The diagnostic (`challenge.cpp`) uses instrumented routines (`instrument.py`) from the numerical package, replacing the reporting action with a callback and supplying sparse simulated moment storage. All 67 top slots, the ordinary transform, the eight-plus-three-bit shell transform, the compact shell index and comparison loops are exercised. Each test sums all supersets independently with alternating signs and opposite endpoints under subtraction. It checks all four scalar division corners, clipping, root sums, uncertain denominators, illegal sentinels, parity and the full set of callbacks. The ordinary (`direct.log`) and compact (`small.log`) variants each tested 128 mixed and 192 shell supports on synthetic data, 655,360 nodes and 9,013,481 legal comparisons. The largest observed endpoint error was below $6.33\cdot10^{-7}$.

The score clipping argument assumes the archived universal budget bound within $[-5,5]$. With $u=2^{-24}$, a clipped endpoint error is at most $5((1+u)^2/(1-u)-1)$ for two conversions and one quotient in binary32. Twice this plus the final sum rounding fits each stated cushion at the corresponding sum precision. The grid arithmetic fits signed 64-bit under the archived bound on individual lower moments. I did not regenerate those moments, terminal transfer jobs or linear multipliers, nor independently repeat the numerical shell and mixed sweeps on their actual grids. Structural separation alone says nothing about strict positivity on other rows.

## Replay

Use a writable Linux directory, Python 3.11 or newer with assertions and a recent GCC. The compiled routines use C++20, OpenMP and BMI2. The synthetic kernel test requires the original AVX-512 features. The driver uses a temporary subdirectory and one numerical thread. Supply the ten-pin package path as its first argument.

~~~sh
bash run.sh /path/to/pkg10 summary
bash run.sh /path/to/pkg10 kernels
bash run.sh /path/to/pkg10 full
~~~

Summary uses only Python and the saved traces. Kernels reconstructs all support masks and runs the synthetic tests. Full adds the geometry, graph counts, both isolation checks and all batch digests. I ran the individual computations and the summary and kernels drivers. The combined full driver was assembled from those steps.

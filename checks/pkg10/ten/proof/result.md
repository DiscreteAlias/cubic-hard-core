# A ten-pin refit and a complete shell obstruction

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../../../VERIFICATION.md) for current checks.

Lunars Research · Result · Cubic hard-core model · 27 December 2026

## Finite result

Use the same radius-three system (`../../pkg9/nine/proof/result.md`) at $\lambda=1$. Denote feasibility through $k$ additional pins by $\mathcal F_k$. A nonroot query may have up to $k$ other nonroot pins and a free, vacant or occupied root. A root query may have up to $k+1$ nonroot pins. Require both branches legal. Write $\mathcal S_{10}$ for the tenth-layer rows supported on eleven sites of the third shell, in every orientation.

**Computer-assisted theorem.** The [new point](../candidate/weights.txt) lies in $\mathcal F_9$ and passes every row in $\mathcal S_{10}$. Its root occupancy lies strictly between 0.17900466119340698937406472664806 and 0.17900466119340698937406472664807. At the preceding point (`../../pkg9/nine/point/weights.txt`) exactly nine classes of $\mathcal S_{10}$ fail, with 336 labelled images. Every one of these nine fails throughout the joint convex hull of $X_4,\ldots,X_9$. In particular the new point is outside that hull.

Writing $H$ for the old joint convex hull, the separation is
$$
\varnothing\ne\mathcal F_9\cap\mathcal S_{10}\subsetneq\mathcal F_9,
\qquad H\cap\mathcal S_{10}=\varnothing,
\qquad \mathcal F_{10}\subseteq\mathcal F_9\cap\mathcal S_{10}.
$$
Here $\mathcal S_{10}$ denotes the set of pairs passing those shell rows. Thus the extra shell tests cut down the old feasible set while still admitting a common exterior.

The tenth-pin system for arbitrary shared exteriors remains open. The previous strict inclusions $\mathcal F_{10}\subsetneq\mathcal F_9\subsetneq\mathcal F_8$ stand. This is an internal finite calculation. There is no new spatial mixing bound and no assertion of priority.

## Sharp shell maximum

In one orientation T1 has free root, query $(2,1,0)$, occupied sites $(-3,0,0),(0,-3,0)$ and vacant sites
$$
(-2,-1,0),\ (-2,0,-1),\ (-2,0,1),\ (-1,-2,0),\ (0,-2,-1),\ (0,-2,1),\ (1,2,0),\ (3,0,0).
$$

At both points T1 is the unique maximizing class on $\mathcal S_{10}$. The bounds are strict.

| Point | Lower bound | Upper bound |
|---|---:|---:|
| $X_9$ | 1.001609852313599193138798 | 1.001609852313599193138799 |
| Refit | 0.999752245136690423280429 | 0.999752245136690423280430 |

All nine geometries and response intervals (`more.tsv`) use canonical orientations. The old sweep (`../past/proof/outer.log`) and new sweep (`outer.log`) use different lookup strategies for large subsets. The event check (`link10.log`) ties their near-maximum rows to integer counts and compares the old failures with all 195 previously selected classes. Exactly five belong to that list. The remaining four were found by replacing a single site in the five starting supports.

The T1 row alone gives a lower bound on the maximum for every point in the six-point convex hull. Its 21 polarized ratios have a unique minimum at the $(9,9)$ entry. The earlier point attains this bound on the entire shell. Thus the joint-hull minimax over $\mathcal S_{10}$ is exactly its old T1 value with unique optimizer $X_9$. The result is unchanged on adding every previous layer or the other selected cases that pass at $X_9$. It does not identify a maximum over the unknown part of the tenth layer.

A larger obstruction (`caps.md`) applies when the probability and signed arrays are mixed independently. With no coefficient caps, just A, U and T1 force a maximum of at least 1.00008689220148747698…. With all 20 component caps, the sharp minimum is 1.00064252993326503850…. Only two caps and two tests are needed for the latter lower bound. The upper bounds are for the selected objectives. They are not claimed on the entire shell in the independent family.

## Coverage for the refit

The [linear checks](budget.log) cover all oriented masks and all 149 budget keys. The complete earlier-level check (`summary.log`) covers 17,646,486,820,487 classes. The highest of these levels had 2,243,466,677 support orbits. Its direct passes resolved 736,508 supports. All claimed checks concern the same pair of arrays for every row.

| Disjoint part of the new layer | Classes | Labelled comparisons |
|---|---:|---:|
| Delete a forced vacancy | 106,340,757,491,630 | 5,103,718,297,527,118 |
| Complete third shell | 898,548,754,840 | 43,127,070,801,920 |
| Added by at most two substitutions | 3,137,243,727 | 149,931,783,672 |
| Added by the dispersed tests | 689,048,016 | 33,066,047,064 |
| All six root neighbors or no third-shell site | 417,447,806 | 19,908,606,872 |
| **Covered** | **107,243,549,986,019** | **5,147,048,274,766,646** |
| Outside the proof | 36,659,773,366,186 | 1,759,462,633,834,086 |
| **Entire new layer** | **143,903,323,352,205** | **6,906,510,908,600,732** |

The [methods](method.md) give the deletion proof, its separate complementary count and the two shell algorithms. The coverage checker (`coverage.log`) verifies the disjoint totals. The certified proportion is 74.52472082492439% of classes. It measures logical coverage, without any assumption about the difficulty or distribution of violations in the remaining classes.

Substitution (`replacements.log`) starts from the nine failure supports and permits any two site changes, then credits every query and legal assignment on each resulting support. It gives 241,167 supports in all, of which 60,904 are already in the shell. The dispersed panel (`spread.log`) adds 198,077 distinct nonshell supports. Additional exact extensions of the nine individual tests by one more pin give 882 placements, 733 classes and 32,448 labels (`next.log`), all passing at the refit. This is a selected eleventh-level observation.

The complete inner families (`inner.log`) cover every support contained in the radius-two ball and every support containing all six root neighbors. These are 137,408 support orbits after removing their intersection. The [residual census](remaining.tsv) counts the remaining supports and tests by shell. Every class outside the proof uses at least one third-shell site and at least one interior site, and misses at least one of the six nearest neighbors. Exactly 4,067,678,760,079 of these classes have a single interior site.

## Evidence and remaining risk

Three fresh reviewers examined the earlier theorem. The geometry review (`../../a10cover/REVIEW.md`) reconstructed all lower-layer support orbits and legal counts for the ninth-pin layer, including the zero accounting, with scalar rechecks of 15,304 direct edge supports and 142 independent high supports. [The arithmetic review](../../a10intervals/REVIEW.md) checked all 73,407,868 lower intervals, the two direct selection plans, exact archived split counts, selected higher moments and all linear constraints. It gives a missing quantitative range justification for the previous floating-point proof. The hull review (`../../a10hull/REVIEW.md`) recounted 5,760 integers, reproduced all 300 placements and 105 coefficient tests and proved the uncapped independent-mixture result.

The reviewers could consult the earlier archive. They did not independently rerun every numerical response. The new refit and new shell sweeps have internal cross-checks and replay code. Independent full verification of those calculations remains outstanding.

The solver used local linear approximations to find one candidate among ten active terminal laws. It imposes no restriction on the feasible set in the problem statement. The exact two-branch constraints after clearing probabilities are quadratic in variable arrays. The evidence therefore establishes a partial feasibility result and exclusions for specified families. It gives no unrestricted dual certificate.


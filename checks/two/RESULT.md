# Two first-shell sites at unit activity

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

Lunars Research · Computational result · 27 December 2026

## The finite statement

Fix the [ten-pin exterior](candidate/weights.txt) and its root normalization. Write $L_j=\{x\in\mathbb Z^3:\|x\|_1=j\}$. Take a nonroot support $S$ consisting of two sites from $L_1$ and nine sites from $L_3$. For a nonroot query $q\in S$, the other ten sites are fixed and the root can be vacant, occupied or free. For a root query fix all eleven nonroot sites. Let $E$ denote these conditions. Use only pairs with both probabilities positive. The [procedure](METHOD.md) establishes on this domain

$$
0\le R(E,q)=(-1)^{\|q\|_1}
\left(\frac{D(E,q=1)}{P(E,q=1)}-\frac{D(E,q=0)}{P(E,q=0)}\right)
\le 1.
$$

The laws and signed coefficients are identical across the full set of 48 signed coordinate permutations. Both maxima below occur in classes that were still open after the [one-interior result](../one/RESULT.md). Each row of the table gives strict rational endpoints for the exact maximum, a single orbit of 48 labelled tests, on its respective domain.

| Pair | Lower endpoint | Upper endpoint |
|---|---:|---:|
| [Opposite](proof/peaks2.log) | 0.980837360351619510387720630173099693 | 0.980837360351619510387720630173099694 |
| [Perpendicular](proof/peaks3.log) | 0.990748961166422907035727576500015847 | 0.990748961166422907035727576500015848 |

One choice of representatives makes every outer datum identical.

| Datum | Both maximizers |
|---|---|
| Query, root | (−1,−1,−1), free |
| Occupied | (0,0,3), (0,3,0) |
| Vacant on $L_3$ | (−3,0,0), (0,−3,0), (0,0,−3), (0,1,2), (1,0,2), (1,2,0) |
| Vacant on $L_1$ | (0,1,0) and either (0,−1,0) for the opposite pair or (0,0,1) for the perpendicular pair |

Consequently T1, with $R=0.999752245136690423\ldots$, remains the unique maximizing orbit on the union of *all tenth-layer supports with at most one interior site* and *this pair family*. A pair containing a second-shell site lies outside the new family.

## What was added

| Pair | Support orbits | Full classes | Earlier or forced | Other previously separated | Newly certified |
|---|---:|---:|---:|---:|---:|
| Opposite | 10,219,200 | 258,282,707,016 | 23,498,867,912 | 1,061,805,143 | 233,722,033,961 |
| Perpendicular | 40,794,568 | 1,032,957,820,240 | 93,974,432,368 | 6,444,303,384 | 932,539,084,488 |
| Total | 51,013,768 | 1,291,240,527,256 | 117,473,300,280 | 7,506,108,527 | **1,166,261,118,449** |

The complete comparison count is 61,970,505,062,400 labelled tests. The disjoint increase is 55,972,494,492,846 labelled tests. The [reconciliation](proof/reconcile.log) brings the tenth layer to 112,619,319,624,138 of 143,903,323,352,205 classes (78.26040219%) and 5,405,059,859,046,230 of 6,906,510,908,600,732 labels. There are 31,284,003,728,067 classes still open. These counts give every class equal weight.

## A finite relocation result

The [census at 0.98](proof/upper.log) gives exactly **202 classes** with $R\ge 0.98$. None is equal to 0.98. Two are opposite and 200 perpendicular, with 9,072 labelled images in total. This includes 174 new classes and 28 earlier substitutions. All have a free root, two vacant first-shell pins, an outer query, and exactly two occupied pins at signed axial tips on distinct axes. The sorted absolute values of the query are $(1,1,1)$ in 106 classes and $(2,1,0)$ in 96.

For each such row $r$ and **either** first-shell site $a$, remove its vacancy and fix $b\in L_3\setminus S$ to spin $s$. Write $R_{a\to b,s}$ for the new response, retaining the same query, remaining pins and root status. There are 29 possible targets. For every choice of $r,a$, **at least three** and at most twenty targets increase $R$ if set vacant. No occupied replacement increases $R$. The sharp bounds (`proof/fine.log`) below use open intervals with rational endpoints.

| Quantity | Strict lower bound | Strict upper bound |
|---|---:|---:|
| $\min_{r,a}\max_b (R_{a\to b,0}-R)$ | 0.002867391217566417589135246449691423 | 0.002867391217566417589135246449691424 |
| $\min_{r,a,b}(R-R_{a\to b,1})$ | 0.004010521769771086702712842146908969 | 0.004010521769771086702712842146908970 |

**Counting convention.** Choose one representative per original class. Count both choices of the removed site and all targets even if a residual symmetry interchanges them.

| Operation | Larger response | Same | Smaller response |
|---|---:|---:|---:|
| Drop one vacancy | 378 | 0 | 26 |
| Move it to a vacant target | 3,853 | 0 | 7,863 |
| Replace it by an occupied target | 0 | 0 | 11,716 |

Deletion helps for both choices in 180 classes, one choice in 18 and neither choice in **four**. A concrete counterexample to deletion also attains the minimum best gain. Take a free root, query $(1,1,1)$, occupations $(-3,0,0),(0,-3,0)$ and vacancies

$$
 (-2,-1,0),(-1,-2,0),(-1,-1,-1),(-1,0,0),(0,-1,0),(0,0,3),(0,3,0),(3,0,0).
$$

The response starts at $0.986693692572175921\ldots$. Removing either first-shell vacancy gives $0.984739756395249070\ldots$. Moving $(0,-1,0)$ to $(1,-2,0)$ as a vacancy gives $0.989561083789742339\ldots$. Swapping the first two coordinates handles the other vacancy. The standalone checker (`../Lunars-Cubic-First-Shell-Pairs-Arithmetic.py`) uses embedded integer marginals for both cases and for the least loss at an occupied target.

At the perpendicular leader (`proof/moves3.log`), moving $(0,1,0)$ to $(-1,2,0)$ gives the earlier one-first-shell leader up to exchanging the last two coordinates, with response $0.996362953481694003\ldots$. At the opposite leader (`proof/moves2.log`), moving $(0,-1,0)$ to $(-1,0,2)$ gives $0.995983027218307907\ldots$.

## Failed conjecture and limits

At 0.96 both first-shell sites must still be vacant and the query must be outer. The free-root requirement fails. The largest counterexample (`proof/exception.log`) has a vacant root and response strictly between 0.962980044124482948312688590606923234 and 0.962980044124482948312688590606923235. It has query (−2,−1,0), occupied (0,3,0), (3,0,0) and vacant (−3,0,0), (−1,−2,0), (0,1,0), (0,2,−1), (1,0,0), (1,2,0), (2,0,−1), (2,0,1).

The relocation calculation concerns only the stated tail for this exterior and this exact profile. No induction across shell counts follows from it. Feasibility of the full ten-pin system and strong spatial mixing at unit activity remain open. The previously established activity bound is unchanged.

## The smallest fixed lists of improving vacancies

There is a shorter test for finding *some* improvement in this tail. Normalize the unordered occupied tips to $(3,0,0)$ and $(0,3,0)$ by **any** signed permutation. In this frame, fix a list of third-shell coordinates in advance. Disregard listed sites that are already in the support. The list must supply a strict improvement for either choice of first-shell vacancy, in every such frame, for all 202 classes. Only a vacancy is placed at the new site.

**The minimum list size is three.** The only minimum lists are
$$
 A\cup\{(1,1,1)\}\quad\text{and}\quad A\cup\{(1,1,-1)\},
 \qquad A=\{(2,-1,0),(-1,2,0)\}.
$$

The primary pair $A$ works for 392 of the 404 choices on class representatives. In the other twelve, both third choices work. Taking the best available site in either triple improves the response by at least $0.000662755634773208$ by directed bounds. The sharp gain in the earlier table allows all 29 sites. No sharpness claim is made for this smaller bound.

If one also requires the **list as a set** to remain unchanged by every symmetry preserving the unordered tips, the minimum size is four. Exactly two lists attain that size. They add either $(1,1,\pm1)$ or $(0,0,\pm3)$ to $A$, taking both signs in the selected pair. A different six-site proposal, adding $(2,0,\pm1),(0,2,\pm1)$ to $A$, fails in one of the 404 choices.

### A short lower-bound certificate

Use the normalized occupations above and leave the root free. In the following table all eight listed sites are vacant before removing $(0,1,0)$.

| Case | Query | Original vacancies |
|---|---|---|
| I | (−1,−1,−1) | (2,1,0), (2,0,1), (1,2,0), (1,0,0), (0,1,0), (0,0,−3), (0,−3,0), (−3,0,0) |
| III | (1,−2,0) | (−1,2,0), (0,2,1), (0,2,−1), (1,2,0), (0,1,0), (−1,0,0), (2,−1,0), (0,−3,0) |

Case II exchanges axes one and two in case I, including the removed vacancy. Direct integer marginals (`proof/lower.log`) show that case I allows just the improving sites $(-1,2,0),(0,2,1),(0,2,-1)$. Case II therefore allows just $(2,-1,0),(2,0,1),(2,0,-1)$. The 13 improving sites in case III are disjoint from both triples. A universal list must meet each of these three pairwise disjoint sets. This lower bound uses only these three oriented cases.

The list calculation (`proof/targets.log`) contains the upper bound and the uniqueness classifications. The definition makes the coordinates depend on the occupied tips alone once the frame is chosen. A rule allowed to adapt to the other pins or to pick a convenient frame after seeing the full event is a different problem.

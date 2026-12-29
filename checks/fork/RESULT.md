# Outward moves at a fixed shared exterior

Lunars Research · Computer-assisted finite results · Cubic hard-core model at $\lambda=1$

## 1. The complete profile

Keep the [rational exterior](candidate/weights.txt) fixed throughout. Its SHA-256 is ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562. In the radius-three $\ell^1$ ball on $\mathbb Z^3$, write $L_i$ for shell $i$. Use a support of eleven distinct nonroot sites, one in $L_1$, two in $L_2$ and eight in $L_3$. For a nonroot query pin the other ten and leave the root free, occupied or vacant. Also query the root with all eleven sites pinned. Count only tests with both branches legal. The probability and signed measures are $P,D$. A comparison is unforced if no fixed vacancy is adjacent to an occupation fixed in both branches.

**Theorem 1.** Every comparison in this profile satisfies
$$
0\le R_q(E)=(-1)^{\|q\|_1}
\left(\frac{D(E,q=1)}{P(E,q=1)}-\frac{D(E,q=0)}{P(E,q=0)}\right)<1 .
$$
Here $E$ denotes the fixed pins. A class is an orbit of a comparison under all 48 signed coordinate permutations, including reflections. A support orbit forgets the query and the spins.

| Second-shell sites adjacent to the first | Interior types | Support orbits | Comparison classes | Gain after exclusions |
|---|---:|---:|---:|---:|
| Both | 3 | 61,207,060 | 770,043,064,927 | 102,291,884,630 |
| One | 13 | 397,615,548 | 5,618,766,064,813 | 886,007,769,762 |
| Neither | 16 | 477,083,504 | 8,161,272,066,489 | 2,764,937,961,693 |
| Total | 32 | 935,906,112 | 14,550,081,196,229 | 3,753,237,616,085 |

The gross labelled count is 698,340,477,473,178. The [trace and ledger](proof/reconcile51.log) subtract earlier forced or directly tested rows, additional exact zeros and the previous isolated-site reduction. Starting at 122,457,509,810,456 already credited classes gives 126,210,747,426,541 of 143,903,323,352,205, or 87.70523465…%. That leaves 17,692,575,925,664 classes outside the ledger. This is a cumulative fraction of the tenth layer under the earlier counting convention.

The [extrema](proof/joint51.log) have the following open rational enclosures. See also the [doubly adjacent](proof/joint22.log) and [at least one adjacency](proof/joint35.log) subtotals.

| Population | Lower endpoint | Upper endpoint |
|---|---:|---:|
| All | 0.991084502133366848340592904966219616 | 0.991084502133366848340592904966219617 |
| Both adjacent, all | 0.987066859167661004098225530715992481 | 0.987066859167661004098225530715992482 |
| Unforced or newly credited | 0.979813713755615881068546453878965708 | 0.979813713755615881068546453878965709 |

Both global winners have a free root and query $(-2,-1,0)$. Each is one orbit of 24 labelled comparisons. The [full winner](proof/peaks23.log) has occupations at $(0,3,0),(3,0,0)$ and vacancies at
$$
(-3,0,0),(-1,-2,0),(0,1,0),(0,2,0),(1,2,0),(2,0,-1),(2,0,0),(2,0,1).
$$
The two axial vacancies in shell two are redundant. For the [unforced winner](proof/peaks20.log), keep only $(3,0,0)$ occupied and use the vacancies
$$
(-3,0,0),(-1,-2,0),(0,1,0),(0,2,0),(1,1,0),(1,2,0),(2,0,-1),(2,0,1),(2,1,0).
$$
It belongs to the doubly adjacent group. This comparison was previously open.

## 2. Strict outward paths

A step deletes one or several fixed inner pins from $L_1\cup L_2$ and adds the same number of spins at previously unused sites of $L_3$. Keep all other pins, the root status and query. Once added, an outer pin stays. An increase means that the *response* strictly increases. It takes us closer to the upper edge of the unit test.

**Theorem 2.** For every unforced comparison in this profile with $R>97/100$, a single replacement followed by two simultaneous replacements leads strictly uphill to a comparison supported entirely in $L_3$. Every first step can be chosen to add a vacancy and leave an unforced comparison. Both increases can be made greater than 0.001, with final response greater than 0.985. Two is the sharp worst-case maximum step size. One is the sharp worst-case number of new occupations needed.

There are 281 such classes, with 12,432 labelled images. The [threshold check](proof/levels51.log) excludes equality at 0.97 in the unforced population. All 981 comparisons strictly above 0.98 contain a forced vacancy.

| Adjacencies | Unforced above 0.97 | Admitting a strict single move | Admitting the full path |
|---|---:|---:|---:|
| Both | 153 | 153 | 153 |
| One | 123 | 123 | 123 |
| Neither | 5 | 5 | 5 |

**Geometry of the endpoints.** The root is free and the query belongs to shell three in all these sources. Choose perpendicular signed unit vectors $u,v$ with $u\cdot q,v\cdot q<0$. The only occupied outer pins at the end are $3u$ and $3v$. Every new vacancy is an outer neighbor of $2u$ or $2v$. At most one tip needs adding. The [route certificate](proof/passage.log) lists 28 terminal classes, with their values verified by two integer transfers. Its least certified gain for either step exceeds 0.00107175. Every selected endpoint exceeds 0.9858314. It assigns a particular route to each source. The inner release and the destination sites may depend on the source. The [method](METHOD.md) explains the fields of each record. There is no minimality claim for the size of this terminal list.

T1 denotes the [earlier all-outer maximizer](../pkg10/ten/proof/result.md), with value 0.99975224513669042328… . Exactly 39 of the high sources can preserve their query and all original outer spins in an image of T1. Every one of those can reach it in two strictly increasing steps of sizes one and two if the first addition may have either spin. Here the earlier optimality statement is inherited. The counts and paths to T1 are checked afresh.

**The first step alone.** In the doubly adjacent cases all 153 high classes admit an improving second-shell release adding a vacancy without creating a forced pin. Across the full profile, allowing either newly added spin suffices for a second-shell release in every class. Requiring the new site to be vacant while releasing a second-shell pin fails on two classes. The strict first gains in Theorem 2 may use a first-shell release.

Make the query coordinates nonnegative in nonincreasing order, and require a proposed destination list to work under every signed permutation doing so, including tie cases. In all 582 frames a strict gain is possible using a vacancy on one of
$$
(-2,-1,0),\ (-2,0,-1),\ (-2,0,1),\ (-2,1,0),\ (0,-2,-1).
$$
Either inner shell can supply the released pin. [The hitting-set calculation](proof/rule51.log) excludes every four-site list, even allowing either spin and any interior release. This cardinality statement concerns a single improvement. The same five sites are not required to support the two-step construction.

[The prospective test](proof/overall51.log) used a different fifth site, $(-1,-2,0)$, after the doubly adjacent cases, and required a second-shell release with an unforced, vacant addition. Excluding the already seen geometry 24 as well as the three starting geometries, that list failed in 20 of 262 normalized frames from six of 123 classes. The five-site solution displayed above was chosen after inspection.

If the first-shell site specifically must be released, 59 of the 281 classes can improve and 222 cannot. Requiring that its replacement be vacant reduces the 59 to 50. Two pairs that overlapped in the first pass have opposite signs under [exact recomputation](proof/direction.log). The change in type 25 is $+0.00000547691608303\ldots$ and in type 30 it is $-0.00000030180203220\ldots$. The counts here resolve the two uncertain entries for this restriction in the first-pass tables.

## 3. Why the two allowances are necessary

### A strict single gain need not extend to a full path

Leave the root free, query $(-1,-1,-1)$ and occupy $(0,0,3),(0,1,1),(0,3,0)$. Place vacancies at
$$
(-3,0,0),(0,-3,0),(0,0,-3),(1,0,0),(1,0,1),(1,0,2),(2,0,1).
$$
The value is 0.971198392487207320… . All 60 proposals releasing a second-shell pin and adding a vacancy lose. One second-shell release adding an occupation gains. Five single improvements lead to earlier obstructions with two second-shell pins.

| Transitions | Proposed | Legal | Strict improvements |
|---|---:|---:|---:|
| [First](proof/escape.log) | 180 | 172 | 15 |
| [Second from each of the 15](proof/chains.log) | 1,740 | 1,684 | 14 |
| [Third from the 10 distinct states](proof/finish.log) | 560 | 560 | 0 |

Six of the first fifteen winners can continue. Greedy first choice achieves at most 0.98249270345446… after a further gain, below the best reachable 0.98265256534588… . Even allowing a loss on the third step, all these endpoints lie below the initial response. This proves the lower bound on the maximum step size for an increasing path.

Keep the same seven original outer spins and query. Among [all 32,480 assignments](proof/outer3.log) of spins to three unused outer sites, 389 increase the value and none tie. The maximum is in
$$
(0.99092325969411883666650926306171,\ 0.99092325969411883666650926306172).
$$
One optimal path first releases $(1,0,0)$ and adds a vacancy at $(-1,0,2)$. The new value is 0.975708548865503422… . All 112 legal single moves there lose. Release both second-shell sites together and add vacancies at $(0,2,\pm1)$ to reach the maximum.

### Even simultaneous moves can require a new occupation

For this second example, both second-shell pins neighbor the first. Query $(2,1,0)$ with free root. Occupy $(0,-3,0)$ and prescribe vacancies at
$$
(-2,-1,0),(-2,0,0),(-1,-2,0),(-1,-1,0),(-1,0,0),(0,-2,-1),(0,-2,1),(1,2,0),(3,0,0).
$$
The [value](proof/vacancy.log) is 0.9728537253000683469966… . The best of all $\binom{30}3=4060$ completions adding only vacancies has value 0.9711742212753675824955… . Two reflected triples tie. With either common sign they add $(-2,0,\pm1),(-1,-1,\pm1),(1,-2,0)$. Thus every vacancy-only route fails, even if all three pins may move together.

Instead release $(-1,-1,0)$ and add a vacancy at $(-2,0,1)$. The resulting comparison has value between 0.97559 and 0.97562. Release the remaining two interior sites together and add the occupation $(-3,0,0)$ and vacancy $(-2,0,-1)$. This gives T1. These two examples prove separate sharp lower bounds. They need not be the same source.

## 4. Reverse test of the previous obstructing geometry

The [reverse census](proof/pullback.log) fixes the earlier 128 strict single-move obstructions with two second-shell pins and nine third-shell sites. For each, remove one of the eight fixed outer spins and insert either spin at any first-shell site. There are 12,288 potential move orbits. The target stabilizers are trivial. Excluding 2,048 illegal and 3,072 forced cases leaves 7,168 moves from 5,313 unforced source classes, with 255,024 labelled sources. Only three interior types can occur.

| ID | Potential starting classes | Above 0.97 |
|---|---:|---:|
| 31 | 759 | 1 |
| 47 | 3,036 | 0 |
| 48 | 1,518 | 0 |

Every one of the 7,168 moves strictly increases the response. The sole high parent, with 48 images, is the first example in Section 3. It reaches five of the 128 obstructions. An alternative releasing a second-shell pin and adding an occupation also improves that source. Thus a strict first gain is consistent with reaching a state from which every single release loses.

**A larger family without a lower cutoff on the starting score.** Take the 386 earlier unforced two-second-shell comparisons above 0.97 with precisely three fixed occupations $3u,3v,u+v$, where $u$ and $v$ are perpendicular signed coordinate directions. These include all 128 obstructions. Consider every unforced parent of one of these 386 comparisons under a first-shell release. Membership in this parent family imposes no threshold on the parent's response.

* The [calculation](proof/bridge.log) finds 14,912 such source classes, with 713,832 labelled sources. All have a strictly increasing path to the third shell with steps of sizes one and two.
* Among 1,030,848 **labelled** first moves into the 386 comparisons, 1,030,656 improve and 192 lose. These are counts of moves. A single source may contribute several. Every losing move has an alternative improving choice at its source. One orbit required a direct integer comparison, giving a loss of 0.00000655543878948… .
* At the second step always free both second-shell pins and add vacancies at $2u+v$ and $u+2v$. Direct inclusion-exclusion from the supplied occupied moments certifies a second-step gain above 0.00263 for each of the 386 intermediate classes.
* The intersection with Theorem 2 has three classes. The union therefore gives strictly increasing routes for 15,190 unforced starting classes, with 726,144 labelled images. In this union at most two releases per step and at most one new occupation still suffice. The two examples in Section 3 show that each allowance is sharp.

The first-step geometry in Theorem 2 and the prescribed second step here are different prescriptions. The larger statement does not require the initial addition to be vacant, the tips to point away from the query or a uniform first gain above 0.001. The selection of the larger family uses the earlier 386 responses. It does not cover every source in the profile below 0.97.

## 5. What happens beyond this profile?

**Inside radius three with eleven additional pins.** Occupy the root, query $(3,0,0)$ and occupy the five other axial tips, $(2,\pm1,0),(2,0,\pm1)$ and $(-1,0,\pm1)$. The [signed response](proof/next7.log) is strictly between $-0.0001145025827663088799930$ and $-0.0001145025827663088799929$. All single deletions restore the unit test for this example. Holding the nine common third-shell occupations fixed, the [entire slice](proof/cap.log) adds any two spins from the 52 other available nonroot positions, counting blocked sites as candidates for a vacancy. Across all three root statuses there are 2,004 legal classes and [four negative classes](proof/breaks.log), each with the root occupied and two occupied second-shell additions. Restoring six axial query directions gives 96 labelled failures. This example lies one conditioning level above the present profile.

**With a fourth shell.** [The identification theorem](IDENTIFICATION.md) gives an exact geometric criterion for when the inner data fix a gate response. It allows arbitrary gate weights and imposes local flip identities inside the ball. In dimensions $d\ge2$ and radius $r\ge2$, the fewest other pins identifying a given next-shell comparison is $2d-1-\min\{s(q),r\}$, with $s(q)$ the number of nonzero query coordinates. At this fixed pair, the least number forcing an individual fourth-shell violation under these identities is three. Occupations $(0,3,0),(1,1,\pm1)$ force $R_{(2,2,0)}=1.123450933261…$ with the root free. The lower bound concerns each comparison separately. Joint feasibility at two pins is open here.

## 6. Checks and scope

The [method](METHOD.md) and [replay instructions](../../VERIFICATION.md) separate verification of recorded arithmetic, fresh integer counts and a full sweep. One interval implementation covered the full domain. A different indexing and subtraction route sampled 26 supports per geometry. The live table check compared 336 branch enclosures with exact masses. Two integer counters agreed on the 1,120 component branch counts for 56 possible extremizers, 80 more counts for four threshold cases, and 80 for the optional first-shell restriction. They also checked all 560 counts for the 28 terminal orbits. The scan retained 908,035 comparisons for detailed quantitative analysis. The proof of absence of missed contenders relies on the complete interval computation, with the prior coverage and destination data used as inputs.

These are finite, computer-assisted results for a specified exterior and a separate combinatorial identification theorem. They do not establish tenth-layer feasibility on the outstanding supports, rule out other exteriors, prove strong spatial mixing at activity one or establish literature priority.

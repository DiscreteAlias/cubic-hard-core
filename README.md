# The hard-core model on the cubic lattice

**Lunars Research** · Strong spatial mixing, extremal boundary influence and finite exterior laws

## Strong spatial mixing

For every uniform activity $0\le\lambda\le0.9785564$, the hard-core model on induced subgraphs of $\mathbb Z^3$ has **strong spatial mixing**, even with arbitrary common pins. The [first four intervals](mixing/README.md) reach 0.97770048. A [further integer calculation and scalar proof](mixing/extension/README.md) check 4,749,044 states through 0.9784 and extend the endpoint to 0.9784215. A [truncated correction](mixing/audit/scalar/scalar.md) reaches 0.9784223. An [independent audit](mixing/audit/direct/README.md) checks the band through 0.9784 and its walk geometry. A [finer mesh and a new scalar calculation](mixing/fine/README.md) extend the direct interval to **0.97855** and the uniform result to **0.9785564**.

At $\lambda=1$ we prove [strong spatial mixing in slabs up to fourteen layers thick](consistency/aggregate/README.md#strong-spatial-mixing-in-slabs), with arbitrary holes and common pins. The horizontal dimensions are unbounded. The full three-dimensional case at one remains open here.

[Current research state](consistency/README.md) · [Reproduction guide](VERIFICATION.md)

## How far does consistency reach?

[Three steps of shared-site consistency](consistency/three/README.md) allow two explicit computation trees with persistent probability gaps, at least **0.0660002** and above **0.0605** respectively. The [uncompressed check](consistency/three/reviews/gap/README.md) recovers the first gap even for two finite unpinned trees agreeing through any depth $n$ with at most nine further levels. In this class [root response can grow exponentially](consistency/three/reviews/gap/README.md#stronger-root-response-from-the-raw-margin). An [independent geometry check](consistency/three/reviews/geometry/README.md) identifies where both examples disagree about a single physical site. These are obstructions to this tree method. Neither tree comes from one induced lattice region.

[Local weights using actual occupation probabilities](consistency/three/README.md#geometry-and-the-actual-occupation-probability) leave a specific family of five-child exceptions. The tests include two induced lattice regions that defeat earlier fits.

[Four-step consistency](consistency/four/README.md) eliminates both examples. Four explicit repairs still disagree one step farther out. Their positive gaps through depth 13 leave long-range behavior open. A [general argument](consistency/four/hierarchy.md) separates every finite radius from the next and gives a sufficient aggregate test for all omission policies. On [physical ordered prefixes](consistency/aggregate/README.md#a-physical-prefix-that-defeats-short-unweighted-blocks), independent cut inputs defeat its unweighted form at every length through 14.

On actual regions at one, the [true derivative sum](consistency/physical/response.md) contracts exponentially on [paths ending at least 30% of their length away](consistency/travel/README.md) in ambient distance, under the specified orders. This also controls paths containing many long segments of that kind. The [sharp upper bounds using only current four-shell geometry](consistency/physical/README.md) force exponential growth on positive coordinate paths in every order. True probabilities on those same paths give exponential decay.

The [stationary criterion](consistency/physical/stationary.md) gives an equivalent target. Failure of mixing would require a stationary distribution of recursion steps in which branching entropy exactly offsets the loss from multiplying true occupation probabilities. The [independent review](consistency/physical/review/README.md) bounds the mean occupation probability of any such law strictly between 0.229 and 0.2415.

The [joint occupation test](consistency/joint/README.md) shows that such a law would encounter more than 3.135 intact squares per step on average. It would take the earlier route around a square on more than 20.28% of consecutive step pairs. The [signed response construction](consistency/joint/flow.md) also recovers branching probabilities from one joint law and its response across all orders of the same neighbors. For this optimizer [joint moments on at most five sites](consistency/joint/projection.md) suffice to evaluate all six square and occupation tests.

The [stationary feasibility checks](consistency/feasibility/README.md) give an upper bound of 7.18 on mean square count and link missing squares to mean occupation loss. A joint test separates 585 candidate laws. A 210-column refit passes it, but [ordinary moments conditioned on the incoming symbol and degree](consistency/feasibility/ordinary.md) exclude all 795 candidates even with arbitrary branching. These finite families leave the physical equality problem open.

The [independent audits](consistency/feasibility/audit/pool.md) certify a unique pooled optimum and [classify the minimal pair tests](consistency/feasibility/audit/drift.md). At unit activity, [zero score forces crossings of the ordinary potential](consistency/reversals/README.md) in both directions, even forcing upward crossings outside the known two-ball edge type.

[A full two-ball with only one site leading out](consistency/reversals/gates/README.md) cannot account for all the missing decrease at zero score, even with an arbitrary exterior beyond that site. A [sharp five-child bound](consistency/reversals/gates/peak.md) exhibits a sign reversal in an infinite component. To cross zero outside the original symbol pair, a full two-ball [needs at least five exterior sites](consistency/reversals/gates/cross.md).

The [direct jump theorem](consistency/reversals/jumps/README.md) and [sharp source bound](consistency/reversals/turns/geometry/README.md) force a rise of more than 184,293 from a four-child state to a state with at most four children with probability above $1/765$ at zero score. A [single missing site](consistency/reversals/holes/holes.md) admits 29 types of crossings and can [increase either turn's maximum](consistency/reversals/holes/peaks.md), but all five-child states together cannot supply the required jumps.

At unit activity every stationary zero-score law would need [turns to a shared corner](consistency/reversals/turns/shell/full.md) with **at least nine two-step paths and at least six distinct visible sites** at the source. The frequency exceeds **$1/5258$** and each counted jump raises the ordinary potential by [at least 184,600](consistency/reversals/turns/paths/README.md#the-cost-of-a-large-shell). The [34 exceptional local geometries](consistency/reversals/turns/shell/exceptions.md) admit a separate certificate and a signed entropy cost. The [earlier pressure audit](consistency/reversals/turns/audit/README.md) and [one-corner calculation](consistency/reversals/turns/single.md) give separate checks on larger events.

The [sharper geometry requirement](consistency/reversals/turns/ten/README.md) forces turns with at least **ten paths and six visible sites** at frequency [above $1/60122$](consistency/reversals/turns/transfer/README.md). An [independent sweep](consistency/reversals/turns/ten/audit/README.md) checks all 241,181,776 compatible nine-path comparisons on the final table.

For the event with at least nine paths, the [return to the next such turn](consistency/reversals/turns/returns/README.md) gives an exact criterion for strong spatial mixing. With [the same occupation used on both sides of each edge](consistency/reversals/turns/returns/coupled/audit/README.md), the combined weight of all first returns within **29 steps** contracts by a factor at most [**0.996288**](consistency/reversals/turns/transfer/README.md#the-short-return) in a weighted norm. The earlier [16-step reconstruction](consistency/reversals/turns/returns/audit/README.md) and [optimal single-vertex obstruction](consistency/reversals/turns/returns/local.md) identify a limitation that this resolves. The [endpoint estimate](consistency/reversals/turns/transfer/README.md) leaves a sufficient target of **0.0036** for lengths 30 through 19,300 in its clipped weight. Contraction at one for all return lengths remains open.

The [complete-turn estimate](consistency/reversals/turns/returns/whole/README.md) covers all exits of every four-child source, even with a factor of **1.1153** on each marked corner. The corresponding [first-return inequality](consistency/reversals/turns/returns/whole/README.md#first-returns-without-a-horizon) works at every length under an explicit condition counting five-child and low-degree steps. At zero score [more than one in 1,161 completions](consistency/reversals/turns/transfer/README.md#the-product-thresholds) must be followed within 19,000 steps by a return violating this condition.

At zero score [pairs of five-child vertices](consistency/reversals/turns/returns/five/pressure.md) have frequency above 6.46% and below 50%. Runs of at least two start with frequency above 2.88% and have [mean length below 5.98](consistency/reversals/turns/returns/five/lengths.md) when sampled at their starts. The [uninterrupted run bound](consistency/reversals/turns/returns/five/suffix.md) is 0.79836 per edge. Individual products can still grow in a [physical tube](consistency/reversals/turns/returns/five/tube.md).

The [joint entry and exit estimate](consistency/reversals/turns/returns/five/crossings.md) gives **0.86134** summed over complete runs of length two through six, and **0.92219** over all lengths from two onward. These sums start and end at nonfull vertices. The [joint pattern theorem](consistency/reversals/turns/returns/five/adjusted/audit/README.md#combining-the-two-audits) forces an isolated five-child vertex, a marked pair return after 8–500 steps and a completed run of two through six, in that order with disjoint defining histories within each triple, at frequency above $1/16014$ at zero score and span at most 6,599 steps.

For the pair stopping rule a [49-site induced graph](consistency/reversals/turns/returns/five/failure/README.md) defeats the original 500-step test in a single step. A [different height](consistency/reversals/turns/returns/five/budget.md) gives $25/24$ for the unrestricted sum at all lengths. In the [seven-step height](consistency/reversals/turns/returns/five/adjusted/README.md) the sum through seven is at most 0.9738. A [physical box](consistency/reversals/turns/returns/five/eight/README.md) gives more than 0.0160973291 at length eight alone, ruling out the proposed separate allowance of 0.01265. The same box defeats the original and [revised separate allowances](consistency/reversals/turns/returns/five/eight/README.md#the-revised-separate-allowances-also-fail) for every height of spread at most two. An [induced region on 119 sites](consistency/reversals/turns/returns/five/eight/corner.md) has zero returns through seven and more than **0.032334623761** at eight. Even varying the height within the same spread, this term alone exceeds 0.01265.

The [direct verification](consistency/reversals/turns/returns/five/adjusted/audit/README.md) improves the sufficient cumulative threshold through 500 to **0.991077** in the seven-step height. The [joint estimate](consistency/reversals/turns/returns/five/eight/joint.md) includes all earlier returns plus 53.7% of the eighth term at factor 0.999996816, or 35.875% of the eighth term at the sufficient threshold. The full 500-step inequality remains open.

For [all return lengths](consistency/reversals/turns/returns/reference/README.md) on physical regions the infimum weighted factor is at most one. The [full memory-ten walk](consistency/reversals/turns/returns/reference/walk.md) instead admits exact occupation equations with return expansion. Keeping more past deletions and using those same reference occupations gives contraction below 0.9949 on physical paths. The [remaining occupation gain](consistency/reversals/turns/returns/reference/README.md#a-necessary-gain-at-zero-score) must pay an explicit entropy cost at zero score.

[Reversals cannot be confined to full two-balls](consistency/reversals/outside.md). Regardless of the exterior, stationary zero score forces an upward crossing of zero between two incomplete forward two-balls with probability greater than $1/14000$ per step.

At the turn $(0,2)$ with five children and nonnegative potential, [conditional odds bound the local coefficient](consistency/reversals/odds/README.md) below 0.246485353. A [mixture of two one-hole regions](consistency/reversals/odds/mixture.md) passes every earlier odds test and exceeds 0.24585. A [joint comparison of two pins](consistency/reversals/odds/audit/README.md) excludes this mixture using only single and pair probabilities on seven sites through radius two.

## Unit activity

How much can a small window tell us about the hard-core model just outside it? In the cubic lattice, three occupied sites in shell three already determine a response in shell four that exceeds one for the candidate studied here. The same candidate passes every test in three large families inside the window. The difference matters when looking for a law that works under arbitrary conditioning.

[Seven-page overview](docs/outward-moves.pdf) · [Proof of the identification theorem](checks/fork/IDENTIFICATION.md) · [Numerical results](checks/fork/RESULT.md) · [Verification guide](VERIFICATION.md) · [Coverage record](docs/coverage.md)

## Extremal boundary influence

Fix the origin and let the boundary be the retained sites at ambient Manhattan distance $r$. At unit activity, how far apart can two assignments there push the root occupation probability? Interior holes are deletions. Write $p_i$ for the full radius-$i$ ball's root probability.

| Distance | Verified domain | Maximum difference |
|---|---|---:|
| [Five](radii/five/README.md) | Every induced interior containing the root | $p_4-p_3 = 0.381459828013\ldots$ |
| [Six](radii/six/README.md) | Every induced interior containing the root | $p_4-p_5 = 0.365326397358\ldots$ |

In each stated domain equality requires a full interior. The retained boundary must cover every site one shell inward, so some boundary deletions can tie. At distance six, the [inner-shell reduction](radii/six/inner.md) leaves 630 possible third-shell profiles. The [screen](radii/six/screen.md) excludes 530. A [mixed comparison](radii/six/mixed.md) handles the 99 remaining nonempty profiles. With no third-shell holes the proof compares both endpoints under every fourth-shell deletion set. These are results for a fixed ambient sphere. Extremality at larger radii remains open here.

## A three-pin obstruction

Write $B_r$ for the ball of graph radius $r$ about the origin, and $L_r$ for its last shell. For a probability law $P$, signed measure $D$ and event $E$ fixing some spins, put $S(E)=D(E)/P(E)$. For a query $q$ with both branches possible, test

$$
0\le R_q(E)=(-1)^{\|q\|_1}\big[S(E,q=1)-S(E,q=0)\big]\le 1.
$$

At the [fixed rational pair](checks/fork/candidate/weights.txt), the unpinned root response is one. Occupy $(0,3,0)$ and $(1,1,\pm1)$, leaving the root free. For $x=(1,2,0)$ these pins block all neighbors except $q=(2,2,0)$. A unit-activity flip at $x$ gives equal masses to $(x,q)=(0,0)$ and $(1,0)$, for each of the two measures. Thus the inner data determine both branches at $q$. The resulting response is **1.123450933261…**.

[The proof and minimality check](checks/fork/IDENTIFICATION.md) show that three other pins are necessary to force an individual fourth-shell violation in this sense at this pair. The general theorem also gives a sharp count for *identifying* a query, whether or not it violates the test. For $d,r\ge 2$, with $s(q)$ the number of nonzero coordinates of $q\in L_{r+1}$, this count is

$$
k(q)=2d-1-\min\{s(q),r\}.
$$

The identification theorem allows arbitrary weights on the next shell and assumes local hard-core flip identities inside the ball.

## What can a change of exterior repair?

These bounds use different assumptions. Each rules out a root response of one under its own list of comparisons. The links give the normalization, required extensions, branch conditions and rational certificates.

| Positive law | Signed direction | Required tests | Upper bound on root response |
|---|---|---|---:|
| [Any mixture of the ten active fields](checks/separation/README.md) | Any real combination of those ten | 49 | $<0.99841$ |
| [Fixed reference law](checks/wide/README.md) | Centered direction in the span of all 51 fields | 50 | $<0.899029$ |
| [Each of 102 branch masses within 0.3% of its reference value](checks/wide/README.md) | Same centered span | 50 and stipulated successive pin tests | $<0.994126$ |

The last row allows positive laws outside the field family. Its tolerance applies individually to branch probabilities.

## Inside the radius-three ball

A profile $(a,b,c)$ gives the number of nonroot sites in shells one, two and three. A nonroot query uses one of the eleven sites. Pin the other ten and leave the origin free, vacant or occupied. A root query fixes all eleven sites. Classes identify signed coordinate permutations, including reflections. The following three profiles satisfy $0\le R<1$ throughout at the fixed pair.

| Profile | Support orbits | Legal comparison classes | Maximum $R$ (truncated) |
|---|---:|---:|---:|
| [(0, 2, 9)](checks/second/RESULT.md) | 519,936,740 | 10,579,162,281,030 | 0.9947673911… |
| [(2, 1, 8)](checks/trident/RESULT.md) | 275,352,044 | 4,813,955,358,411 | 0.9879922316… |
| [(1, 2, 8)](checks/fork/RESULT.md) | 935,906,112 | 14,550,081,196,229 | 0.9910845021… |

**Outward moves.** In $(1,2,8)$ there are 281 classes above $0.97$ with no vacancy forced by a fixed occupation. Every one can strictly increase its response by moving one inner pin out, then the other two together, keeping the query and original outer pins fixed. Each increase can exceed $0.001$. [Explicit examples](checks/fork/RESULT.md) show why some steps must move two pins and why a new occupied site can be necessary.

**Limits.** The [cumulative record](docs/coverage.md) credits 126,210,747,426,541 of 143,903,323,352,205 tenth-layer classes, including earlier calculations. It leaves 17,692,575,925,664 open. A separate [eleven-additional-pin example](checks/fork/proof/next7.log) has negative response with the root occupied. These finite results leave general exteriors and strong spatial mixing on $\mathbb Z^3$ at $\lambda=1$ open.

## Verify locally

On Linux with Python 3.11 or newer, Bash and GNU core utilities, run from the repository root.

~~~sh
python3 verify.py quick
python3 verify.py radii
python3 verify.py mixing
python3 verify.py all
bash mixing/extension/replay.sh
bash consistency/travel/replay.sh
~~~

`quick` checks restored file digests, gate identification, the ten-field and 51-field certificates and two standalone arithmetic checks. `radii` rebuilds the independent-set counts with GNU C++17 and GMP. `mixing` rebuilds the four walk automata and verifies the integer inequalities. `all` includes the mixing and radius calculations and checks the recorded scans for all three profiles. The two shell commands regenerate the extra activity band and the displacement certificate separately. These commands do not repeat the exhaustive profile searches. For fresh C++ counts, resource requirements and full sweeps, see [VERIFICATION.md](VERIFICATION.md).

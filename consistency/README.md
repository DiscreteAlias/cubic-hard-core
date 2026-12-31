# Research state at unit activity

Updated 30 December 2026. For the whole cubic lattice the [proved uniform interval](../mixing/fine/README.md) now ends at **0.9785564**. Unit activity is covered in slabs of up to fourteen layers. The [radius-five and radius-six extremality results](../README.md#extremal-boundary-influence) use a different experiment with the boundary at a fixed ambient distance.

## Results and limits

| Question | Current result | Evidence |
|---|---|---|
| Does three-step consistency enforce decay? | No. Two distinct policies sustain positive gaps at every depth. | [Original certificate](three/README.md), [independent physical route check](three/reviews/geometry/README.md) |
| Are pins needed to witness failure? | No. At each depth $n$ two unpinned trees agree in their first $n$ moves and differ in root probability by at least 0.0660002. Both heights are at most $n+9$. | [Independent integer calculation on 58,227,567 rows](three/reviews/gap/README.md) |
| Can uniformly bounded positive weights using true marginals rescue this tree class? | No. The root response on a single tree for each $n$ grows at least exponentially. | [Proof](three/reviews/finite/README.md), [stronger constants](three/reviews/gap/README.md#stronger-root-response-from-the-raw-margin) |
| What changes at four steps? | Both three-step witnesses are excluded. Four consistent replacements fail at five steps. One state search reached 135 million distinct keys. Persistent influence remains open. | [Construction, checks and resource limits](four/README.md) |
| Can any finite radius force global realizability? | No. Every increase in radius is strict. For a fixed tree, admitting masks at all radii suffices. | [Separation and diagonal argument](four/hierarchy.md) |
| Can one bound the number of exceptional rows along every physical path? | The proposed frequency bound fails even in a three-by-three tube. A seven-weight estimate contracts there below 0.951 in every order. | [Exact transfer and rational test](aggregate/README.md) |
| Is a short, unweighted aggregate test enough? | No through length 14 when the cut messages are independent. | [Physical prefix and derivative calculation](aggregate/README.md#a-physical-prefix-that-defeats-short-unweighted-blocks) |
| What is proved on actual induced regions? | Strong spatial mixing through activity one in slabs of at most 14 layers, with arbitrary holes and common pins. | [Oriented walk construction and integer checks](aggregate/README.md#strong-spatial-mixing-in-slabs) |
| Can arbitrary block length rescue the sharp four-shell upper bounds? | No. Even the three positive directions give growth above 1.0738 per level in every order. The true factors give decay below 0.831 on those paths. | [Two exact counts and proof](physical/README.md) |
| Which paths are controlled at one on arbitrary regions? | For the prescribed orders, the sum for length $n$ paths with displacement at least $3n/10$ decays exponentially. Long segments with this property can also be combined. | [Signed directions and 952,984-row check](travel/README.md) |
| What would settle the full lattice at one? | A strict level bound at one fixed length using true probabilities for all rooted induced regions would suffice. It is also necessary at some length. | [Response and block equivalence](physical/response.md) |

## A stationary target for the remaining paths

The [stationary criterion](physical/stationary.md) makes the remaining question precise. Take limits of actual recursions and choose a random step so that the distribution of the marked tree is unchanged on moving to the child. The greatest possible mean branching entropy minus mean log loss equals the exponential growth rate of the true level sums. It is at most zero. Strong spatial mixing fails exactly when a law attains zero. Such a law must visit five-child rows more than 15.6% of the time, have mean occupation probability at least 0.2 and have mean step of Manhattan norm below 0.292. The [independent review](physical/review/README.md) strengthens these to a five-child frequency strictly between 23.6% and 80%, a mean occupation strictly between 0.229 and 0.2415 and a mean displacement norm below 0.29155. The existence of an equality law is open.

### Joint laws and stationary flow

The [joint occupation bounds](joint/README.md) require more than 3.135 intact squares on average and an early square route on more than 20.28% of consecutive step pairs. After vacating the current vertex, compare the probability all its neighbors are vacant with the product of their individual vacancy probabilities. The mean log ratio must exceed 0.00232. Physical path weight outside these bounds decays exponentially.

If mixing fails, one can also [recover the step probabilities from signed cylinder masses](joint/flow.md). One collection of vacancy scores supplies increments for every ordering of the neighbors. Equation (2) there transports the signed masses between parent and child without dividing by a small step probability. The [five-site reduction](joint/projection.md) extracts both the early-route probability and the occupation products from radius-two moments on sets of at most five sites. A unit cap from a single maximizing vertex need not persist after rerooting.

A [memory-ten calculation](feasibility/walks.md) bounds the mean square count above by 7.18 and raises the lower bound on mean occupation to 0.22978. It forces positive frequencies both of states with at most three children and of states below the square maximum for four or five children. At a given mean log loss, two joint inequalities can force much higher frequencies.

The [full five-site calculation](reversals/turns/shell/full.md) forces a shared turn with **at least six distinct visible sites and at least nine paths**, still with frequency greater than $1/5258$ at zero score. It checks all 698 additional geometries on the same table as the ordinary and eight-path inequalities. This is a necessary condition for failure at one.

The [first-return test](reversals/turns/returns/README.md) considers successive completions of this event. The [occupation-dependent bounds](reversals/turns/returns/coupled/README.md) give a weighted factor of 0.9238 through 17 and 0.9893 through 28, with different weights. At zero score more than $1/243$ of completions must have a next completion 17 through 40,000 edges later, and more than $1/2055$ a next completion 29 through 40,000 edges later. The [independent reconstruction](reversals/turns/returns/audit/README.md) checks the previous 16-step bound and the exact endpoint sets. A [local inequality covering all gap lengths](reversals/turns/returns/bellman.md) is equivalent to strong spatial mixing.

The [two-edge certificate](reversals/turns/paths/README.md) keeps the frequency above **$1/5268$** even after requiring nine or more two-step paths at the source. This needs at least five distinct visible second neighbors. Averaging the physical shell counts conditional on the four exceptional sites being unblocked raises the guaranteed jump to **184,600**. A source with exactly two visible sites can occur without contributing to the required count. A [sharper interpolation estimate](reversals/turns/paths/review/README.md) improves this frequency to **greater than $1/5258$**. The [unrestricted refit](reversals/turns/shell/exceptions.md) preserves this frequency outside all 34 one-exit exceptions for arbitrary actions. The [joint exterior polynomial](reversals/turns/shell/entropy.md) and signed pressure calculation give an additional cost when the later arm responds weakly.

### What survives finite transport tests?

A [joint separation certificate](feasibility/README.md#a-pooled-test-on-585-columns) rules out all mixtures of the first 585 local laws. Releasing one signed coefficient restores feasibility of the pooled test. A new fit with 210 columns also matches the stronger geometry balance equations and all six new walk tests, yet fails ordinary transport at four-child states.

An [integer potential on occupations](feasibility/ordinary.md) decreases on each of the 3,596 listed edges, excluding these 795 ordinary laws for any choice of step distribution. It requires only the incoming symbol, the number of children and fourteen one-site or two-site moments at each end. Any physical stationary law must leave a specified neighborhood of these measurements. A full two-ball shows why the decrease cannot be assumed on arbitrary physical data.

The [independent reconstruction](feasibility/audit/pool.md) proves uniqueness of the pooled optimum and restores feasibility on dropping the zero-score equation. Of the 126 quartets among the nine ordinary pairs, [exactly five](feasibility/audit/drift.md) suffice to separate the 3,596 edges.

On all physical limits, [zero score forces reversals](reversals/README.md). Each level in $(-145000,0]$ must be crossed in each direction with probability above $1/860$ per step. Excluding the symbol pair $(0,2)$ still leaves upward crossings with probability above $1/100000$.

[Two consecutive edges](reversals/match.md) force a mismatch with the individual listed templates. At zero score, more than 9.09% of steps must have distance above 0.01248533 even when both endpoints must be away from every full forward two-ball.

### The two-ball reversal under zero score

[With unbounded continuation](reversals/gates/peak.md) the sharp five-child occupation maximum is $0.459496728501916\ldots$. A straight ray with alternating leaves realizes it and retains a reversal larger than 266,000. Every five-child occurrence with $p\ge0.4594$ in a stationary law has a full forward two-ball and exactly one exterior neighbor of that core.

[All 37 geometries with one such exit site](reversals/gates/README.md) together have probability below 0.004 under zero score. They contribute less than 935.34 in mean shortfall from a drop of 998. At least 62.66 must therefore come from other edges. [Crossing zero outside the original symbol pair](reversals/gates/cross.md) requires an incomplete core or at least five exterior sites. The [weight calculation](reversals/gates/weights.md#a-constraint-on-branching-everywhere) also predicts the branching distribution to within 0.07054 in mean total variation. Whether these restrictions can hold together on one physical law remains open.

A [conditional occupation bound](reversals/outside.md) now rules out confinement of reversals to **any** full two-balls. Each level from $-4000$ to zero must be crossed upwards with both endpoints incomplete, with probability above $1/14000$ per step. This holds regardless of how many sites lead out of the core. The remaining problem must allow reversals on incomplete cores.

[A four-site test at turn 2](reversals/turn2.md) excludes a local law with positive potential and $p\sum_i p_i>0.245697$. This law survives even positive association under arbitrary pins. The conditional odds at a shell-two site reveal the inconsistency when one neighbor is vacant and two remote sites are occupied.

### What is forced on consecutive turns?

The [independent audit](reversals/jumps/audit/README.md) verifies all three jump frequencies. The [geometry calculation](reversals/turns/geometry/README.md) gives the sharp rise on each turn with arbitrarily long past and future. In every stationary equality law a direct jump from four children to at most four occurs with probability above $1/765$. The expected positive variation on these jumps exceeds 240.9059.

A [memory-ten calculation](reversals/turns/README.md) forces the actual path through a shared square after a turning jump from four children to at most three. Requiring a source with $V\le-184320$ [still gives frequency above $1/6147$](reversals/turns/outside.md). The [local minimum](reversals/turns/geometry/square.md) over all continued square events lies slightly lower at 184319.11684210…. Close to this minimum two routes carry the signed mass to one exterior component in an exact proportion. A [three-step comparison](reversals/turns/single.md) also removes every source whose shared corner is its only site at graph distance two. The same frequency holds with both restrictions. The [direct audit](reversals/turns/audit/README.md) strengthens that joint bound to $1/5268$.

The [joint response comparison](reversals/turns/response.md) works across arbitrary earlier vacancy sets on both arms. A late route forces the earlier branch to carry at least $17/642$ of the late route's mass. For an early route via a child with at most three exits, the intervening branches through the later one collectively carry at least $149/2176$ of the early route's mass. This applies to the signed optimizer constructed under failure of mixing. A remote perturbation illustrates why the second comparison uses a sum. The [block argument](reversals/turns/signed/README.md) bounds the mean mass outside the largest branch on the restricted sources by more than $1/86044$. With [two visible sites](reversals/turns/signed/two.md), the local coefficient exceeds $0.25769$. For a one-exit arm of mass $a_i$ touching a shared corner, [joint exterior odds](reversals/turns/signed/named.md) force the other arm to carry at least $a_i/7$. With [three visible sites](reversals/turns/signed/threshold.md) the whole competing arm can be silent under a remote perturbation. The same is possible at five visible sites and nine paths. Among the [366 labeled one-exit choices](reversals/turns/signed/five.md) there, the specified competitor must carry at least $a_i/128$ in 332. Each of the other 34 admits a remote perturbation with zero response on that arm.

In the [five-child odds example](reversals/odds/mixture.md) the two physical components agree through radius three. Their mixture satisfies the elementary odds comparisons through radius two, but [two different pins on a common geometry](reversals/odds/audit/README.md) exclude it using just singles and pairs on seven sites within that same two-ball.

## How the tests fit together

A physical ordered prefix records the smaller graph arising from each successive deletion. The same lattice site can have different probabilities in different smaller graphs. Availability must agree wherever the deletion histories require it. An abstract radius-$r$ tree copies all the availability information on consecutive ball intersections, yet can assign conflicting values to a site after it leaves the ball. A failure on such trees can therefore be a failure of the proof method alone.

There is a useful direction in which consistency *does* suffice. Any block of length $N$ inside a radius-$N$ tree is a physical prefix. A strict uniform aggregate derivative bound on all those prefixes with independent cut values would handle every omission policy at that radius. The [block argument](four/hierarchy.md#a-quantitative-alternative-to-looking-for-a-worst-path) gives an endpoint test, together with geometry and probability weights extracted from a successful block.

The [displacement bound](travel/README.md#many-disjoint-segments) reduces the remaining physical problem to paths with few long segments making substantial progress. The unrestricted level sum has a polynomial bound from the covariance identity. What is missing is a strict block inequality for these paths together with the controlled contribution. A second approach is to keep jointly attainable exterior probabilities in the [finite geometry test](physical/response.md#why-even-radii-can-eventually-suffice). Radius six is the first remaining even radius if one uses the sharp single-mask upper bound. On abstract four-step trees even the sign of the long-term growth rate remains unresolved.

## Where to restart

Run `python3 verify.py consistency` at repository root for the small checks. Use the [verification guide](../VERIFICATION.md#shared-sites-and-aggregate-contraction) for the large replays. The repository stores the source, exact summary tests and regeneration commands. Large per-state tables are reconstructed, and the three-step independent check works directly on raw masks without the earlier multiset quotient.

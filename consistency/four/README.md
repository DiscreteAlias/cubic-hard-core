# Four-step consistency and the first disagreements beyond it

At unit activity the two [three-step policies](../three/README.md) fail the four-step test. Four explicit repairs below pass it at every depth by construction. Every repair fails the five-step test. All have a root gap above 0.28687 **at depth 13**. We have no positive lower bound independent of depth for any repair. The [general argument](hierarchy.md) explains why disagreements just outside a fixed radius are always possible and gives an aggregate criterion for getting past this obstacle.

## Full overlap

Use the same raw walk labels, neighbor orders and frame changes as in the [three-step construction](../three/README.md#the-class-being-tested). A bit says that a site is available. The center is present and the back neighbor absent. The other first-shell bits specify exactly the children, each of which must have a legal labelled transition.

For every retained move from $v$ to $u$, remove the old center, the back site and all neighbors earlier than $u$, forming the deletion set $D$. Impose the equality in physical coordinates

$$
M_u \cap B_4(v)=(M_v\setminus D)\cap B_4(u).
$$

This checks all **88** common positions of two 129-site balls. In the child's coordinates the overlap contains the entire 63-site inner ball and 25 sites on the fourth shell. There are 41 entering positions. The implementation stores 128 off-center bits and treats the center as always available, irrespective of the hard-core spin. At the seed use raw label 1 with the standard frame. Fill the overlap with a virtual predecessor except for $-e_1,-2e_1$.

## Which entering bits to choose

At each raw label, consider all legal one-step successors, even ones subsequently removed by the inherited mask. At each such successor, use the [three-step trial](../three/README.md#how-the-adversary-chooses-a-site) for A or B on its unrestricted test mask. Map each vote into the original frame. An entering target at distance four can have several first directions. Every geodesic towards it steps to a site from which it is an entering third-shell target.

* A forbidden last edge after a legal prefix vetoes the target. An absent trial has no vote.
* Require at least one trial and no veto. Rule 1 keeps the site if every vote favors keeping it. Rule 2 keeps it if at least one vote does.
* Take this single bit for the site and propagate it on every edge of the overlap. Earlier-neighbor deletions still apply. The policies do not equate messages from distinct conditioned graphs.

The count of eligible label and site pairs is 678,217,574. A has 920,942 mixed votes, B has 1,245,698. With rule 1 and rule 2 respectively A omits 3,453,911 and 2,532,969 pairs. B omits 6,152,911 and 4,907,213. These counts concern raw labels, with no frequency weighting.

## Why this works at arbitrary depth

Here is a sufficient rule independent of the numerical scores. Whenever a new site is marked available, require **one legal continuation of the raw label** to that site along a four-step geodesic. Both rules supply such a path. Copy the overlap exactly and generate all available neighbor moves. Then every generated move is legal.

To prove this, suppose there is a first rejected move. The [word generator](../../mixing/walks.cpp) supplies a deletion at the start of a forbidden suffix followed by a hit on a deleted site $z$. An ordinary suffix uses at most 13 moves, plus its preceding symbol. An extra suffix uses 15 moves starting with symbol 1. In either case $z$ was in the overlap and absent immediately after that deletion. It must subsequently have left the ball and reentered, since the move to $z$ was proposed. At the last reentry it was at distance four and marked available. The raw prefix to reentry was legal. Append its legal four-step geodesic to $z$. This would give a raw legal walk hitting the original deletion in no more moves than the rejected suffix.

For clarity, the following details verify the use of the word generator in that last contradiction.

1. No raw legal path with a preceding symbol can hit a deletion within 13 steps of the step that deleted the site, counting that step. Take a shortest such segment. An earlier hit on any first-step deletion or any later deletion would produce a shorter segment. Thus the generator follows this segment without early termination, and records its final hit. Even a deletion at the first actual move has a preceding symbol, the seed 0.
2. At length 15 following symbol 1, the target must be a neighbor of the initial center by parity. Any shortening by a geodesic saves an even number of steps, so the preceding argument applies if the shortened length is below 15. For length 15, an earlier hit on a first-step deletion at step 14 could only be the initial center. The site at step 13 would then be either another first-step deletion or the step-one vertex, itself deleted at step two. Both are impossible by item 1. Any earlier hit on a later deletion has length at most 13 relative to that deletion. Thus the extra search reaches the final step, except possibly when the endpoint itself hits a later deletion. Only a deletion at step two could then have length 14. Its center is the step-one vertex, which is excluded from the initial deleted set, and its deleted neighbors have the wrong parity for length 14. All other cases have length at most 13.

Hence the appended walk cannot exist. In particular the consistency assertion does not extrapolate from a depth cutoff. For these four policies the straight ray also repeats its full state after six distinct states. Each tree has infinite depth.

## Tests in physical coordinates

The two suffixes after prefix 33 in the [independent review](../three/reviews/geometry/README.md) are now both kept, as are the four previously compared routes after 00000010. The next scan tries pairs of five-step geodesics with a physically legal full deletion history and retained first four moves. Starting from the seed, neither a split before the first move nor one after one or two moves gives a mixed answer. The first split length with conflicting answers is three. The counts below are prefix and target pairs, not numbers of paths. Words include the prefix and exclude the initial seed symbol.

| Policy | Mixed pairs at length three | Kept | Last move omitted | Common target |
|---|---:|---|---|---|
| A1 | 44 | 10034300 | 10024300 | $(-1,0,-1)$ |
| A2 | 36 | 10133300 | 10123400 | $(-2,1,1)$ |
| B1 | 59 | 10034300 | 10024300 | $(-1,0,-1)$ |
| B2 | 51 | 10113300 | 10144300 | $(-2,3,-1)$ |

These pairs exclude representation by a single induced region or by a five-step assignment with the same labelled child tree. They say nothing about the rate of decay.

## A separate finite calculation

At the depth-$n$ cut compare vacant and free sites with odds 0 and 1. Earlier leaves are free. Compute extrema bottom up in odds. With $S=2^{48}$, start both accumulators at $S$. For each child with reported integers $l,h$, replace the low accumulator $a$ by $\lceil aS/(S+h)\rceil$ and the high accumulator $b$ by $\lfloor bS/(S+l)\rfloor$. Induction makes $a/S$ an upper bound on the true low odds and $b/S$ a lower bound on the true high odds. This remains valid if rounding reverses some local pairs. The root gap in probability is at least $b/(S+b)-a/(S+a)$. The program uses 128-bit intermediates. In the depth-13 runs a five-ary tree has fewer than $2^{31}$ edges, so even 88 times the count fits the 64-bit counter.

| Policy | Traversed edges, depth 13 | Lower bound on probability gap, rounded down |
|---|---:|---:|
| A1 | 390,108,357 | 0.28687951 |
| A2 | 390,984,117 | 0.28690488 |
| B1 | 388,821,182 | 0.28690763 |
| B2 | 389,921,690 | 0.28694867 |

Each edge also undergoes the reverse coordinate check computed from dot products with the signed axes. This gives 137,265,510,448 site equalities in the four depth-13 runs alone, counting occurrences. The extra floating-point columns headed `ref` are a diagnostic propagation of the initial odds and direction. They supply no certified rate.

## Reproduction

Use a 64-bit GNU/Linux system with Python 3.11, Bash, GNU C++17 and OpenMP. Keep assertions enabled. From this directory run

~~~sh
bash replay.sh quick
bash replay.sh compile
OMP_NUM_THREADS=5 bash replay.sh full
~~~

The first command checks recorded [depth](depth.log) and [route](routes.log) results with rational arithmetic and replays the physical deletion histories. The second compiles the large checks. Only the last constructs the masks and tests all the edges above. It needs several GB of memory and can take many minutes. For reuse, set GRAPH to an absolute path to the public memory-12 graph. Its digest is checked. The reference runs shared the validated labelled graph in memory and ran the route scan separately. The script joins the two checks in a single process and compares the integer columns.


## Lower bound on the size of one state representation

For A1 the [separate state search](project.log) finished level 16 with 113,025,963 distinct states and 258,884,413 transitions examined. During level 17 the search reached its limit of **135,000,000** distinct states. This is a lower bound on the size of the following representation. It does not bound the minimal quotient from below. The run did not get to an all-depth gap or contraction test.

For raw label $i$ let $V_i^0$ contain every off-center bit. In each subsequent round take the union of the five forward positions with the inverse images of the preceding round's masks at legal successors, intersected with the overlap and excluding the positions deleted on that step. The sequence is decreasing by monotonicity. After seven rounds put $V_i=V_i^7$. Every forward test is retained. Any carried child bit in $V_j$ after a legal move comes from a bit in $V_i$ or is fixed by a deletion. Indeed the corresponding inverse image lies in $V_i^8\subseteq V_i^7$. The new shell depends only on the arriving label. Induction therefore recovers the same labelled tree by storing the label and the inherited bits restricted to $V_i$. No inference about equality of the omitted physical bits is needed.

The search compares the complete projected keys after hashing. Concurrent inserts publish immutable keys under a bucket lock. Each level is completed before the next begins. The serial construction and parallel reconstruction agreed on all level totals through depth 12. To repeat the capped run, allow about 7 GB of free RAM and run

~~~sh
OMP_NUM_THREADS=5 bash replay.sh project
~~~

The script compares the level totals with the record. A cap hit is the expected outcome for this experiment, separate from the depth-13 proof.

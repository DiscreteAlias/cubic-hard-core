# Research state at unit activity

Updated 29 December 2026. For the whole cubic lattice the [proved uniform interval](../mixing/README.md) still ends at **0.97770048**. The new endpoint at one below applies to slabs. The [radius-five and radius-six extremality results](../README.md#extremal-boundary-influence) use a different experiment with the boundary at a fixed ambient distance.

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

## How the tests fit together

A physical ordered prefix records the smaller graph arising from each successive deletion. The same lattice site can have different probabilities in different smaller graphs. Availability must agree wherever the deletion histories require it. An abstract radius-$r$ tree copies all the availability information on consecutive ball intersections, yet can assign conflicting values to a site after it leaves the ball. A failure on such trees can therefore be a failure of the proof method alone.

There is a useful direction in which consistency *does* suffice. Any block of length $N$ inside a radius-$N$ tree is a physical prefix. A strict uniform aggregate derivative bound on all those prefixes with independent cut values would handle every omission policy at that radius. The [block argument](four/hierarchy.md#a-quantitative-alternative-to-looking-for-a-worst-path) gives an endpoint test, together with geometry and probability weights extracted from a successful block.

The current calculations favor two next tests. On actual lattice regions, bound **weighted sums** over descendants while using joint restrictions on the cut values. A single shared exterior imposes conditions that independent cut inputs can violate. On abstract four-step trees, reduce the retained information further before testing an all-depth inequality. An individual conflict, a large state count or a positive gap at depth 13 cannot certify such an inequality.

## Where to restart

Run `python3 verify.py consistency` at repository root for the small checks. Use the [verification guide](../VERIFICATION.md#shared-sites-and-aggregate-contraction) for the large replays. The repository stores the source, exact summary tests and regeneration commands. Large per-state tables are reconstructed, and the three-step independent check works directly on raw masks without the earlier multiset quotient.

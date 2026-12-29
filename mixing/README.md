# Strong spatial mixing on the cubic lattice

**Original four intervals.** At every uniform activity $0\le\lambda\le0.97770048$, the hard-core model on finite induced subgraphs of nearest-neighbor $\mathbb Z^3$ has strong spatial mixing with uniform exponential constants. In particular there is a unique infinite-volume Gibbs measure throughout this interval.

The [extension](extension/README.md) adds a band through 0.9784 and a scalar proof through **0.9784215**. It uses the same recursion, walk graph and integer tests. The four original replays below are unchanged.

The [independent audit](audit/direct/README.md) checks all rows of the band through 0.9784 and the geometry of the walk construction. A [separate scalar check](audit/scalar/scalar.md) verifies the subsequent extension and improves it to **0.9784223**.

With a [finer mesh](fine/README.md) the direct band reaches 0.97855 and the scalar argument gives **0.9785564**. The new direct calculation includes an independent row check on 10,589,385,639 cells.

The bound compares two feasible assignments on the same set of pinned sites. Their **disagreement set** $W$ can be far away even when they agree on pins adjacent to the queried site. The bound depends on distance to $W$. This distinction is essential for strong spatial mixing.

This is a fresh computational proof. It does not use the finite-ball or boundary-law results in this repository. For background on dynamic ordered walks and dual contraction, see Lluis Eriksson's [2026 preprint](https://airr.science/papers/ARR-2026-5JPRDT07FR81ETEV/), which reports 0.906 on this lattice. We give the full reductions below. This comparison is specific to that preprint.

## From a graph to a tree of smaller instances

Delete pinned sites and all neighbors of pins occupied in the given assignment. In the remaining graph $G$ let $R(G,v)$ be the occupation odds at $v$. Put $t(G,v)=\log(1+R(G,v))$, so the occupation probability is $p(t)=1-e^{-t}$. For any ordering $u_1,\ldots,u_d$ of the available neighbors, define $G_i=G-\{v,u_1,\ldots,u_{i-1}\}$. Then

$$
R(G,v)=\lambda\prod_{i=1}^d(1+R(G_i,u_i))^{-1},
\qquad
t=f_\lambda\left(\sum_i t_i\right),
\qquad f_\lambda(s)=\log(1+\lambda e^{-s}).
$$

Indeed the odds are $\lambda$ times the probability that all neighbors are vacant in $G-v$. Factor this event into successive conditional probabilities. The derivative of the last recursion with respect to any child message is $-p(t)$. The recursion terminates because the graphs strictly shrink.

The root has at most six children. Every subsequent step is along a lattice edge, with the previous site absent. We bound each subtree below a root edge by a finite automaton with at most five children per state. Missing children are allowed independently at every occurrence of a state. Thus the bound covers hard-core recursion trees in arbitrary induced regions, even when different paths impose further constraints on each other.

## Which branches are impossible?

The walk compiler [walks.cpp](walks.cpp) uses a signed orthonormal coordinate frame at the current vertex. Its $+x$ points along the incoming edge. Use any such frame and previous symbol 0 for a child of the graph root. Directions 0 through 5 mean $+x,-x,+y,-y,+z,-z$ respectively. Direction 1 is unavailable. Symbols 0 through 4 denote directions $0,2,3,4,5$ in that order. The ordering of the five directions depends on the previous symbol.

| Previous symbol | Directions visited in order |
|---:|---|
| 0 | 0 5 3 4 2 |
| 1 | 0 3 5 4 2 |
| 2 | 3 0 5 4 2 |
| 3 | 0 4 3 5 2 |
| 4 | 0 4 5 3 2 |

Keep the frame on a straight step. On a turn from previous symbol $i$ using symbol $a$, take the new $+x$ along the step and the new $+y$ along the old $+x$. Take the remaining old positive axis for $+z$, reversing its sign when bit $5i+a$ of 32262998 is set (bit zero is least significant). This is just a choice of neighbor order.

In passing to a child, delete the current vertex, its already absent parent and all earlier neighbors in the specified order. An earlier direction with no available vertex is already absent. Therefore a step that reaches a deleted site is impossible, irrespective of the region or earlier history. The compiler enumerates finite words that violate this rule.

- Start with a previous symbol and a first step. Track the sites removed by that step, including the back neighbor. Record a forbidden word on hitting one of these sites within $m+1$ steps including the first. The preceding symbol is part of the recorded word. Terminate a branch on a known later deletion or when there are too few steps left to reach any first-step deletion.
- With the extra option enabled, also start with symbol 1, which is last in all five orders. The first-step deleted set in the new frame is exactly the previous vertex and its five neighbors other than the new vertex. Record a hit at length $m+3$, without needing a preceding symbol. Shorter hits need not generate additional words.

Only soundness of recorded words is required. Forgetting an obstruction enlarges the allowed family. All steps use lattice coordinates and signed permutations, so the impossibility of each word is invariant under the choice of initial frame.

The compiler builds a trie of these words, completes missing transitions via suffix links and rejects forbidden transitions. The longest suffix that is a trie prefix determines the next state. Every rejection is witnessed by a forbidden word. The compiler checks that a positive child never has a rejecting fallback. Initialize the automaton by consuming just the previous symbol 0. All legal recursion paths survive.

Finally merge states with equal multisets of child classes, starting with one class and refining to stability. The compiler checks this equality directly for every original state. Labels can now be dropped since the inequalities below depend only on those multisets. Two edges to one class remain two edges.

## A contraction test with missing children

For each state $u$ use a concave function $H_u(t)=\min_k(D_{uk}+b_k t)$, where each $D_{uk}$ is an integer multiple of $10^{-8}$. The slopes and enclosures are specified in [CHECKER.md](CHECKER.md). The desired inequality, for every subset $A$ of the row's child occurrences and the corresponding parent message, is

$$
H_u(t)\ \ge\ \varepsilon+p(t)\sum_{v\in A} H_v(t_v),
\qquad \varepsilon=10^{-6}.
$$

At a leaf check $H_u(\log(1+\lambda))\ge\varepsilon$. For a nonempty subset let $s=\sum t_v=\log(\lambda/(e^t-1))$. For **each** slope $b_k$ the sum is bounded above by $\sum_{v\in A}D_{vk}+b_k s$. For a row of degree $d$ there are just two cases.

1. If all children occur, use the sum of all intercepts at that slope.
2. If any are absent, use the sum of the positive parts of all intercepts minus the smallest positive part, allowing zero. This bounds every proper subset, including cases with negative intercepts.

For an activity band $[L,U]$ and at most $h$ children, $t$ lies between $\log(1+L/(1+U)^h)$ and $\log(1+U)$. Take $h=d$ or $d-1$ as appropriate. Replacing $\lambda$ by $U$ in $s$ for nonnegative slopes and by $L$ for negative ones is an upper bound. The band containing zero uses only nonnegative slopes and a separate small-message estimate. The zero-activity model is deterministic.

[verify.cpp](verify.cpp) proves the inequalities throughout these continuous intervals. A numerical search proposes the intercepts. The proof uses bounded integer arithmetic and rational enclosures, including a final read-only check of **every** row after any repairs.

## Why this gives strong spatial mixing

Induction from the leaves gives $H_u(t)\ge\varepsilon$ for attainable messages. The zero slope and the range test on the intercepts imply $H_u(t)\le4$. Consequently the derivative of the recursion contracts errors measured in units of $H$ by a factor at most

$$
\rho=1-\varepsilon/4=0.99999975.
$$

Indeed for any differentiable interpolation of the child messages, divide the absolute derivative at the parent by $H_u(t)$ and apply the triangle inequality. The multiplier of the maximum normalized child derivative is at most $p(t)\sum H_v(t_v)/H_u(t)\le\rho$.

Let $d$ be the original graph distance from the query to $W$. If $d\ge3$, the two reduced graphs agree through depth $d-2$, including whether the query is forced. Use the same orders in both recursion trees down to that depth. Interpolate linearly between corresponding messages at depth $d-2$. Each endpoint is attainable at the same state. Concavity guarantees $H\ge\varepsilon$ throughout the interpolation on the cut, even if the interpolated values are not attainable. Above the cut, the checked inequality propagates this positivity because it uses only the message recursion and the band limits. Earlier leaves are constant.

The absolute derivative on the cut is at most $\log(1+\lambda)\le1$. Thus after $d-3$ contractions, using at most six children and absolute derivatives at most one at the graph root, integration gives

$$
|\Pr_\sigma(v\text{ occupied})-\Pr_\tau(v\text{ occupied})|
\le \min\{1,(24/\varepsilon)\rho^{d-3}\}.
$$

For smaller distances use the trivial bound one. Disconnected disagreements have no effect. The bound is uniform in the surrounding graph and all common pins. Successive conditioning extends it to any fixed finite query set by summing the single-site errors. In particular boundary dependence disappears in the infinite-volume limit, proving uniqueness.

## Reproduce the certificate

From the repository root run `python3 verify.py mixing`. The default run regenerates the automata, checks [their digests](graphs.sha256), constructs the integer tables and verifies them. [CHECKER.md](CHECKER.md) explains how to save and reload the tables for a separate check. A successful run gives all four of the following intervals. The common denominator of the endpoints is 100,000,000.

| Lower numerator | Upper numerator | Memory | Extra words | Verified states |
|---:|---:|---:|:---:|---:|
| 0 | 94,000,000 | 8 | no | 8,882 |
| 94,000,000 | 96,350,000 | 8 | yes | 29,254 |
| 96,350,000 | 97,200,000 | 10 | no | 102,625 |
| 97,200,000 | 97,770,048 | 12 | yes | 4,749,044 |

The last graph uses a trie with 20,376,419 nodes before merging. A second construction carrying deleted sites in moving frames produced the same four transition files byte for byte. The checked-in generator uses fixed coordinates. The calculation gives a sufficient bound. It does not locate a critical point or settle activity one.

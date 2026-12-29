# Exponential decay for paths with large displacement

At $\lambda=1$ let $G$ be any finite induced cubic region. Start with any order at the initial vertex, then use the [specified moving-frame orders](../../mixing/README.md#which-branches-are-impossible) below that vertex. For a recursion path $\pi=(v_0,\ldots,v_n)$ write
$$
P(\pi)=\prod_{i=0}^{n-1}p_{G_i}(v_i),
$$
where $G_i$ is the remaining graph at the indicated occurrence. Distances below are **ambient** Manhattan distances between lattice sites.

**Result.** For a uniform finite constant $C$,
$$
\sum_{\pi:\,\|v_n-v_0\|_1\ge3n/10}P(\pi)
\ \le\ C\,(0.9991)^n .
$$
There is no restriction on holes, volume, initial frame choices or common pins after their usual reduction. The estimate includes any number of changes of direction. A [consequence below](#many-disjoint-segments) treats paths ending near the root if sufficiently much of the path consists of long segments with large displacement. The sum over all paths is still open.

## A signed walk calculation

Fix one of the eight vectors $s\in\{-1,1\}^3$. Each step has scalar product $+1$ or $-1$ with $s$. At occurrence $i$ below the graph root put $w_i=1$ on a positive incoming step and $w_i=z=4/5$ on a negative one. Use $q=924/1000$. The certificate proves, for every row and every subset of its allowed children,
$$
p_i\sum_{j\text{ child}}H_j(t_j)+10^{-6}
\ \le\ \frac{q}{w_i}H_i(t_i)
$$
when the subset is nonempty. Leaves satisfy $H_i(t_i)\ge10^{-6}$. Here $t=-\log(1-p)$ and the functions $H$ are lower envelopes of 32 affine lines. Consequently $m=0.8\cdot10^{-6}\le H_i(t_i)\le4$ by induction and the slope-zero bound. Dependence on the incoming direction makes the multiplier common to the entire row. In particular it is unnecessary to interpolate the slopes of different children.

For any fixed first child, iterate from level 1 through level $n-1$. The sum of $\prod_{i=1}^{n-1}(w_i p_i)$ over its level-$n$ descendants is at most $4q^{n-1}/m$. If $s\cdot(v_n-v_0)\ge3n/10$, the path has at most $7n/20$ negative steps. Omitting the last step from the product of $w_i$ can only raise it. Thus the unweighted sum for this direction is at most $12q^{n-1}z^{-7n/20}/m$ after allowing six first children and $p_0\le1/2$. The maximum over the eight signed directions is the Manhattan norm. A union bound gives the result since
$$
q^{20} < (0.9991)^{20} z^7.
$$

The same estimates apply to a segment starting at an arbitrary nonroot occurrence. It inherits a valid state and the proof needs no assumption on the path before the segment.

## Many disjoint segments

There is an additional fact specific to **true** probabilities on a single induced region. Without any mixing assumption, at every starting occurrence and in every order the unrestricted level sum obeys
$$
D_k=\sum_{|\pi|=k} P(\pi)\le (65/2)(2k+1)^3 .
$$
Indeed all terms ending at a particular physical site $w$ have the same sign in the [derivative expansion](../physical/response.md#a-derivative-with-no-cancellation). Multiplying each by its final occupation probability, at least $1/65$, gives part of $|\partial_w t_G(v)|\le(1/4)/(1/2)=1/2$. Count the possible endpoints. Exponential growth of the true path sum on the [three-step examples](../three/reviews/gap/README.md#stronger-root-response-from-the-raw-margin) is therefore already impossible in physical regions. This polynomial estimate alone gives no decay.

Call a segment of length $k$ qualifying if its displacement is at least $3k/10$. Fix $0<\delta\le1$. For some finite $L=L(\delta)$, paths admitting edge-disjoint qualifying segments of lengths at least $L$ covering at least $\delta n$ steps have exponentially small total $P$.

To see this, choose $b>1$ with $b(0.9991)^\delta<1$. There is a fixed $K\ge1$ bounding every unrestricted level sum by $Kb^k$ by the polynomial estimate. Increase $K$ to include the qualifying-segment constant. For a fixed selection of $j$ disjoint segments, condition successively on the starting occurrence of each segment or gap. The bound on the sum is at most
$$
K^{2j+1} b^n(0.9991)^{\delta n}.
$$
Mark the first and last edges of the segments. Each set of marks determines the segments by pairing them in order for $L\ge3$. There are at most $\binom n{2j}$ choices and $2j\le2n/L$. Using $\binom n m\le(en/m)^m$ and summing gives an extra factor of at most $K(n+1)(eKL/2)^{2n/L}$ over $b^n(0.9991)^{\delta n}$. Its exponential rate tends to one as $L$ grows. This proves the claim.

Thus for any fixed positive coverage fraction, one can concentrate the remaining problem on paths **without** such a collection. Proving a uniform exponentially small total on this complement would prove [strong spatial mixing](../physical/response.md). The calculation does not settle that complement.

## Verification

[The graph extension](travel.inc) uses the memory-8 trie with extra words. Each of its 119,123 nonempty labels carries three signs giving the scalar products of the moving axes with $s$. Each move takes the signed permutation of the old axes, checked both by dot products and by the explicit symbol rule. The least significant bit marks a negative incoming direction because the first axis is the previous step. The initialization below the root uses label 1 and any applicable signs. All $8\cdot119123=952984$ rows are checked, even if some occur only outside reachable paths.

[The build script](build.py) modifies the original [integer verifier](../../mixing/CHECKER.md) in two places of mathematical significance. It selects activity one with the [slab grid bounds](../aggregate/README.md#scope-and-arithmetic), and replaces the parent chord value by the value times $q/w_i$, rounded down in units of $10^{-16}$ before deducting the unchanged padding. The scaled parent is still concave. The leaf test and all child, curvature and crossing checks are unchanged. With $|H|\le4+3.74\cdot0.694$ on the mesh and $q/w_i\le1.155$, the scaled parent has magnitude less than 8. The child bound remains below 15 in absolute value from $|A_k|\le21$, $p\le0.501$, $|p s_U|\le1$ up to grid rounding. The scaled differences stay below $4\cdot10^{17}$ in magnitude, the crossing products below $1.6\cdot10^{35}$. The multiplication before dividing the parent value uses signed 128-bit integers. Integer repairs precede a fresh check of every row.

The [candidate search](s924.log) stopped at iteration 14. [The verifier](v924.log) recorded 25,155, 1,092, 4 and 0 failed rows in successive repair rounds. [The final read-only check](t924.log) had zero failures. An attempted stronger displacement test with $z=0.84$ and $q=0.936$ was stopped during the numerical search. This gives no exclusion for that target.

From this directory run the following with assertions enabled. The first checks the graph digest and the rate inequality. The second reconstructs the certificate, using GNU C++17, OpenMP, GMP, Python 3, gzip and Bash. Allow about 1 GiB of available memory and 60 MB of scratch storage. Acceptance is independent of the specific numerical search log.

~~~sh
bash replay.sh graph
OMP_NUM_THREADS=4 bash replay.sh
~~~

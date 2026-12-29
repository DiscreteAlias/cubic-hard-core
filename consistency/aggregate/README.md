# Aggregate contraction on induced regions

At unit activity three different tests give different answers. In a tube a central path can meet every local exception condition at every interior step, even though the total weighted influence contracts. On an unrestricted cubic prefix an unweighted derivative test already fails at every length through 14. In slabs one can prove strong spatial mixing for unbounded lateral size, arbitrary holes and arbitrary common pins.

## A path can stay exceptional forever in the limit

Use a finite interval of the tube $\mathbb Z\times\{-1,0,1\}^2$. Start at its leftmost center and always follow the next center in the $+x$ direction in the ordered recursion. This path exists regardless of how the orders are chosen. On entering a new slice the previous centers are gone. From each earlier slice some subset of the four transverse neighbors of its center may also be gone. All sites in the current and later slices remain. Thus each interior center has five children. The missing back site and the absent transverse positions outside the tube give at least 25 holes in the punctured radius-three ball, of which 20 lie in the third shell.

Here is an exact local bound independent of all these earlier choices. At a center at least three slices from either end, keep slices $-3$ through $3$ relative to this center. Condition on all more distant spins. The only additional effects are deletions on the two end faces. Hold earlier centers absent. For the other possibly deleted sites, delete all even and restore all odd for a lower bound on the current center probability. Reverse the parities for an upper bound. The center is even. Indeed, ordering occupations upwards on the even sublattice and downwards on the odd one makes single-site heat-bath updates monotone. Deleting an even site forces it to its minimum and deleting an odd site forces it to its maximum. Coupling updates with common uniforms and using convergence of the finite chains proves the comparison. Averaging over the conditioned spins keeps the bounds.

Each slice has 63 independent masks. A transfer from counts $c$ to mask $a$ sums $c_b$ over $a\cap b=\varnothing$, giving zero to a mask meeting the deletions. Multiply the two inward counts at the central slice. Its activity is one. [Exact counting](tube.py) gives
$$
0.12<\frac{482156944}{3930350841}\le p\le
\frac{324061}{993385}<0.36 .
$$

Consequently, for arbitrarily long paths **every step except a bounded number** meets the four [exception conditions](../three/README.md#a-second-attack-and-the-final-refit). This defeats the proposed sufficient bound of $n/12+O(1)$ such steps per path. It does not say the local ratio at every such step exceeds one, nor that such paths have high probability.

## Seven weights control the whole tube

Classify an incoming edge by the degrees of the old and current sites in the intact infinite tube, before any deletions. Use the following integers for $W$.

| Incoming degrees | 4,4 | 4,5 | 5,4 | 5,5 | 5,6 | 6,5 | 6,6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Weight | 514619 | 754031 | 453707 | 690945 | 1000000 | 608763 | 916013 |

Take $h=\sqrt{Wp}$ with the actual probability. At any nonroot node of any induced subgraph of this tube the previous site is absent. The other potential children form a multiset, including both longitudinal directions when appropriate. For each subset of size $d$, the [Cauchy and arithmetic-geometric mean bound](../three/README.md#geometry-and-the-actual-occupation-probability) yields
$$
\left(p\sum_j h_j/h\right)^2\le c_d\sum_j W_j/W .
$$
The caps $10^7c_d$ for $d=0,\ldots,5$ are $0,1715730,2117852,2299808,2403682,2470880$. The program checks the uniform cap criterion $(d-c_d)^{d+1}\le c_d(d+1)^{d+1}$ for $d>0$. It enumerates all 640 directed incoming positions and subsets combined. The largest rational upper bound is
$$
20766865827/22974062500 < 0.951^2.
$$
Iterating therefore gives
$$
\sum_{|v|=n}\left(\prod_{u\prec v}p_u\right)\frac{h_v}{h_{\rm start}}\le0.951^n.
$$
This includes arbitrary holes and **all** orders. The estimate also holds with a constant prefactor for any other weights uniformly bounded above and away from zero, by changing only the endpoint ratios. This applies in particular to the earlier geometry tables on actual graphs, where nonroot probabilities lie in $[1/33,1/2]$.

## A physical prefix that defeats short unweighted blocks

For the [independent-cut criterion](../four/hierarchy.md) use a full radius-$n$ ball with the back site removed. This occurs below a first graph edge from the back site. Take initial previous symbol 0 and the prescribed frames and orders. Use the **same** probability $7/32$ at every cut occurrence for each $1\le n\le14$. The corresponding log message is $\log(32/25)$.

[The computation](prefix.inc) uses a physical array of deletion counts indexed by the actual coordinates. It keeps the current site and all earlier neighbors deleted throughout a recursive call, restoring the counts on return. With $Q=2^{30}$ and exact leaf data on that grid, bound each product of child vacancies by rounding down after each multiplication of lower bounds, up for upper bounds. Apply $x\mapsto x/(1+x)$ with the same outward rounding. Starting with derivative one at the cut, multiply the sum of child lower derivatives by the lower probability at the parent and round down. Products of probability integers fit in 64 bits. The derivative before scaling is at most $(5/2)^n$, so its scaled sum fits in 64 bits and the program uses 128 bits for its multiplication. The absolute derivative sum is exactly the sum of path products.

[The resulting integers](prefix.log) give $B_n>1.127$ for **every** $1\le n\le14$, in particular
$$
B_{14}\ge 1524095606/1073741824>1.419.
$$
This eliminates these lengths for the unweighted test allowing arbitrary cut values. The prefix is physical. The common cut value need not arise from any shared induced exterior. This is neither a counterexample to strong spatial mixing nor a test of optimal weights.

## Strong spatial mixing in slabs

Let $S_w=\mathbb Z^2\times\{0,\ldots,w-1\}$. The following construction retains the layer and orientation along every path and sums the derivatives of **all** allowed child occurrences. Arbitrary omissions in a row are allowed.

Take the [ordered walk generator](../../mixing/README.md#which-branches-are-impossible) with memory 8 and its extra words enabled. Represent the vertical coordinate by a local axis $k\in\{0,1,2\}$ pointing in the positive layer direction and a layer $z$. When the vertical axis would point down, reflect the whole slab, replacing $z$ by $w-1-z$. This just chooses a coordinate representation. It changes no symbol, order or deletion rule.

The [slab extension](slab.inc) starts from raw state 1 in all orientations and layers for which the predecessor is inside. The only excluded pair is $k=z=0$. For a displacement $d$ in the current frame, first update $z$ by $d_k$ and discard moves leaving the slab. The new vertical axis is the unique frame vector with nonzero component in coordinate $k$. Normalize its sign as above. The code checks this transition independently for both physical signs, all layers, symbols and orders. All potentially needed successor states are added before multiset refinement. Refinement checks equal child multisets, counting repeated entries, for every state.

For $w=13$ this gives 3,075,722 reachable oriented states and **816,191** rows after refinement. The original 119,124 walk labels are sufficient. On $[0.97770048,1]$ the exact verifier passed [all rows](thirteen.log). Two initially failing rows were adjusted during search. The final pass checks the whole graph independently of all corrections.


For $w=14$ the unmodified memory-8 calculation did not certify the endpoint. The first attempted table at activity one failed every row in strict verification. A finer slope search and a trial retaining extra history only for the pair of symbols $(0,3)$ also had widespread initial failures. Their repairs were stopped. These failures concern proposed tables, not impossibility of a proof.

The successful variant changes the ordinary search limit in exactly one place. When the previous symbol is 0 and the next symbol is 2, 3 or 4, use memory 10 in place of memory 8. Thus the extra ordinary words still record actual hits on a deleted site. All other ordinary limits stay at memory 8. The special search from symbol 1 is unchanged. This gives 231,176 raw labels, 7,244,693 reachable oriented states and **1,841,739** multiset rows. The repair rounds found 131, 47, 3 and 0 failing rows, respectively. A separate [final read-only pass](fourteen.log) checked every row with zero failures on $[0.97770048,1]$.

### Scope and arithmetic

The [integer proof](../../mixing/CHECKER.md) supplies 32 slopes $b_k=0.17(k-9)$ and $H_i(t)=\min_k(D_{ik}+b_k t)$. Its full-row, proper-subset and leaf checks are unchanged. The resulting table satisfies
$$
10^{-6}\le H_i(t)\le4,\qquad p(t)\sum_{j\ {\rm retained}} H_j(t_j)\le H_i(t)-10^{-6}
$$
on the required feasible messages. In particular weights depend on the layer, orientation, walk history and the occupation message. For each state they bound the sum over all retained paths, allowing arbitrary induced holes.

The replay script widens just three guards in the verifier. The upper activity is now 1. The grid endpoint is at most 694 in thousandths, and the upper check for $p$ on this rounded grid is $0.501$. These changes preserve the numerical proof.

* $\log 2<0.694$. Twice the degree-20 exponential term still bounds the tail after degree 19 by the ratio test. The logarithm setup checks the same rational argument range and keeps the same error reserve.
* On the padded grid the verifier checks $p\ge0.029$ and $-1\le s_U<4$. Thus $21+4(4+1/0.029)<180$ still supplies the curvature bound. The coefficient magnitudes, scale, chord overlap test and integer overflow estimates do not change. The smallest grid start is at least 30, checked from $L=0.97770048$ and $U=1$.
* The true upper probability is still $1/2$. The higher grid cap is only used to admit the final outward rounding. Numerical search and repair cannot certify a row without the final integer checks.

Therefore the normalized sum of derivatives below the first graph edge is bounded by $0.99999975^n$ over $n$ levels, by multiplying the row bounds and telescoping endpoint weights. The [same comparison with common pins](../../mixing/README.md#why-this-gives-strong-spatial-mixing) applies. Combining with the existing lattice certificate up to 0.97770048 gives **strong spatial mixing on every induced subgraph of $S_{14}$ for every uniform $0\le\lambda\le1$**, with constants independent of both horizontal dimensions and the holes. Smaller slabs embed by deletion. The width-13 run supplies a separate check with shorter memory. This does not give a uniform estimate as the thickness tends to infinity.

### Reproduce

Use Python 3.11, GNU C++17, OpenMP, GNU core utilities, Bash and GMP development headers on a 64-bit Linux machine. From this directory run the desired checks. Keep assertions enabled. The two slab proofs together need several minutes, about 2 GB of available RAM and 100 MB of temporary storage. Counts in the repair phase may vary with compiler and processor. Acceptance requires the exact graph digest and the full integer pass.

~~~sh
bash replay.sh quick
bash replay.sh prefix
bash replay.sh graphs
OMP_NUM_THREADS=4 bash replay.sh 13
OMP_NUM_THREADS=4 bash replay.sh 14
~~~

The quick check regenerates the tube calculation and checks saved derivative bounds. The prefix command rebuilds those bounds in actual deletion histories. The graphs command checks the two oriented automata without searching for weights. The numbered commands regenerate the graph, stream the proposed table to the integer verifier and require its acceptance. Use the all mode to run the prefix and both numbered commands together. To verify the earlier lattice interval separately, run the mixing verification from the [repository guide](../../VERIFICATION.md).

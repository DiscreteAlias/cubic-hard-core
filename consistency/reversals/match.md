# Two consecutive edges already force a mismatch

At unit activity take the [ordinary edge distance](../feasibility/ordinary.md#a-neighborhood-and-a-finite-length-bound) $\delta$ from the 795 templates. Match the two endpoint labels (incoming symbol, number of children) exactly. Take the largest absolute discrepancy in fourteen probabilities per endpoint, then the minimum over compatible template edges. Use distance one if the labels cannot be matched. This compares with individual edges. Proximity to their convex hull is a different question.

**Two-edge result.** For any two successive edges, even without stationarity or zero score,

$$
\delta_j+\delta_{j+1}>0.02497066 .
$$

Thus any stationary law has $\mathbb E\delta>0.01248533$, with probability at least one half that $\delta>0.01248533$. The mean bound improves by a factor above 36 over the earlier estimate from the [potential range](../feasibility/audit/drift.md#a-shorter-segment-bound-for-the-original-potential).

**Away from full two-balls.** For a stationary physical zero-score law let $l$ be the incoming symbol and $i$ the chosen outgoing symbol. Then

$$
\begin{aligned}
\Pr(\delta>0.01248533,\ l\ne0)&>0.1886,\\
\Pr(\delta>0.01248533,\ l\ne0,\ i\ne0)&>0.0909.
\end{aligned}
$$

A full forward two-ball has five children and all seventeen sites reachable in two steps other than the origin. The first step into the recursion gets symbol zero by convention. On any later turn, the predecessor's back vertex is absent at offset $-X-Y$ in the new frame, one of those seventeen sites. A full forward two-ball therefore requires symbol zero. The second inequality still counts mismatches if **every edge incident to any full two-ball with any continuation** is exempted. A family consisting only of those exemptions and the indicated template neighborhoods cannot carry a physical zero-score law.

## One common star

Compute the distance between the target star of each of 3,596 listed edges and every listed source star of the same label. The [checker](match.py) counts 356,409 such comparisons. After multiplying each probability by $10^8$ and rounding down, the minimum maximum gap is 2,497,067. On the five singletons alone it is 459,906. Undoing the floors loses strictly less than one unit in either calculation.

For two consecutive edges with compatible minimizers, the intermediate physical star is the very same object. Apply the triangle inequality there. If either edge is unmatched, the inequality holds directly. In particular the same proof using only singletons gives a sum greater than $0.00459905$. Taking expectations and using that at least one edge in each pair is above half the cutoff gives the stationary assertions.

## Pairing edges between straight steps

Consider the outgoing word along a length-$n$ path. A run of $k$ successive nonzero symbols visits $k$ consecutive states with nonzero incoming symbols. Call the edges leaving these states $e_1,\ldots,e_k$. Only the last of them might fall beyond the end of the observation.

* For the first bound, pair $e_1,e_2$ then $e_3,e_4$ and so on. Count the turns numbered $2,4,\ldots$ in the run. Each count forces one mismatch at a source with nonzero incoming symbol, up to a loss of one at the end of the whole path.
* For the second bound use just $e_1,\ldots,e_{k-1}$. Count turns numbered $3,5,\ldots$. Each count forces one mismatch on an edge whose two endpoint symbols are nonzero.

Each test uses disjoint pairs across all runs. The word starts with an empty run regardless of the incoming history.

## Weighted walk check

Append a flag $b$ to the [memory-ten label](../feasibility/walks.md#the-walk-labels), recording empty, odd or positive even run length as $0,1,2$. On symbol zero reset to zero. On a turn use the new flag $1,2,1$ respectively. For the two tests count a turn from flag 1 or from flag 2 respectively. Let $I(b,i)$ indicate the count and $t=3/10$.

For a label $s$ with $D$ legal exits, the [integer calculation](turns.cpp) checks

$$
c_D\sum_{i\ {\rm legal}}t^{I(b,i)}W(s_i,b_i)\le Q W(s,b)
$$

on all 4,522,176 augmented states, with $Q=0.79686$ or $0.89627$, respectively. All subrows satisfy the same bound with $c_d$ since the [degree caps](README.md#walk-certificate) increase with degree. Only the proposal of positive weights uses floating point.

Use $u=\sqrt{pW}$. Cauchy–Schwarz gives $p\sum_i t^{I(b,i)/2}u_i\le\sqrt Q\,u$. The [same log-sum argument](README.md#walk-certificate) now uses the expectation of $I$ over exits. At zero score the limiting lower bound on expected counts per step is $\log Q/\log t$. The exact checks $0.79686^{5000}<t^{943}$ and $0.89627^{10000}<t^{909}$ finish the proof. The physical path weight on paths with mismatch frequencies at most the respective cutoffs decays exponentially as well, with at most a constant factor from the last unobserved edge.

Run `bash consistency/reversals/turns.sh` at the repository root with GNU C++17, Bash, GNU core utilities and Python 3.11 or later. The script tests both walk inequalities, the two powers and the star comparisons.

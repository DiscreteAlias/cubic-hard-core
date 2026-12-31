# Reachable rows in the 16-step return test

This check starts from the memory-ten walk and reconstructs the [curvature calculation](../curvature.md) at activity one. Through 16 edges the maximum squared upper ratio is at most **0.994263**, below $0.9972^2$. At 17 edges the minimum squared lower ratio is at least **1.045162** on positive coordinates. Both conclusions survive restriction to walk rows reachable from the root.

There is a smaller obstruction at 17. Even if only endpoints of actual [six-site completions](../../shell/full.md) are allowed to receive terminal weight, the same relaxed recursion admits a lower vector amplified by at least **1.049296**. Each row used by this vector has a finite induced-region example. Its intermediate maximizing choices need not be realizable together. This proves a limitation of the relaxation and leaves the physical return question open.

## Which endpoints occur?

Row zero is the first nonroot vertex, one edge from the graph root. Count extra moves to the **source** of the two-edge event, excluding the root edge and the two event edges. Each count below is over distinct walk rows. The last column is exact for finite induced regions with the prescribed orders.

| Minimum extra moves | Reachable starts | Relaxed endpoints | Physical $E_{9,6}$ endpoints |
|---:|---:|---:|---:|
| 4 | 305,768 | 76,006 | 75,959 |
| 5 | 305,362 | 75,522 | 75,475 |

The first row allows exactly five preceding edges among its starts. The second gives a nested set with one additional edge of history. In both cases 47 relaxed endpoint labels disappear.

### Rejected moves and marks

[The walk check](walk.hpp) uses the [specified frames and orders](../../../../../mixing/README.md#which-branches-are-impossible). It reads each edge symbol from its target row and verifies that these symbols are distinct. A missing directed edge requires its neighbor to be absent. Propagate each such obligation to every predecessor, transporting the offset back to the previous frame. A requirement is discharged if the transported site is the predecessor itself, its missing back neighbor, or one of its earlier neighbors. The latter was absent or was deleted by the ordered move. Other obligations enter a queue. The test aborts if any offset exceeds radius seven.

At exhaustion the queue has processed 6,177,646 distinct obligations from 412,340 rejections. None is required at row zero. Induction on the physical path proves soundness of every rejection. The test then builds square flags by lifting each possible second exit into the source frame and checking adjacency to a different chosen arm.

Reachability is computed by first advancing the starting set the required number of steps, then closing under all legal transitions. All 305,910 rows reachable from row zero, including row zero itself, form a forward-closed set. So do the two sets of starts in the table. The relaxed endpoint census tries every four-child source with nonzero incoming symbol, every turning arm and every allowed marked exit. Each such exit can be selected alone at that arm in the relaxation.

### An upper set and explicit witnesses

[The endpoint check](examples.hpp) indexes the 18 sites at distance two from the source in common coordinates. For a four-arm subset, remove any of those sites whose exit is rejected at **any** incident chosen arm. Such a site cannot be present in a physical realization. Passing to an arm deletes the center and earlier siblings, which cannot remove a site at distance two. Thus the same shell of sites applies on every arm.

Select a turning arm and enumerate its nonempty retained exit sets of size at most three with the prescribed exceptions. Remove all its other exits from the common shell, retaining every remaining site. This maximizes both the total number of two-edge paths and the number of visible sites for the fixed arm choice. Count shared retained exits only when those two totals reach nine and six respectively. This produces an upper set of endpoint rows.

For a lower set start at row zero with the back neighbor deleted. Choose the first root child in the order. Enumerate physical prefixes of the required minimum length, then use a breadth-first search keeping one prefix per newly reached row. Replay every stored word in moving coordinates, checking that each step avoids the full past deletion set. All stored words have at most 12 extra moves. Starting from the undeleted neighbors and shell of that prefix, repeat the arm test above. To realize a successful choice, take a finite cube containing the prefix and the whole radius-two neighborhood of its endpoint. Omit the unwanted fifth neighbor, if available, and the unwanted shell exits of the selected arm. These omissions are outside the traversed prefix since every earlier vertex is already in the deletion set. Removing an earlier sibling in advance has the same effect on the chosen branch as deleting it in the prescribed order.

Saving just one word per row is sufficient here because the checker compares **sets**. Every reachable start gets a witness and the witnessed endpoint set equals the upper set in each row of the table.

## Checking the numerical relaxation

[The scalar check](scalar.py) verifies the degree inequalities at their exact minima. For the curvature constants write $e=1/33$, take the rational lower bound $l$ on the optimizing $s$, and put
$$
D=d(1-c_d)/c_d-(1-l)/(2l),\qquad
J=(d-1)\big(2(1-l)+4(l-e)/3\big)-D(l+e).
$$
The checker verifies $D,J>0$ and $J^2<4D^2le$. Thus $J<2D\sqrt{le}$, which rearranges to the required bound $c_d/(1-c_d)<\kappa$ at $l$. Both coefficients defining $\kappa$ increase with $s$. The last scalar tests verify the arithmetic for [gaps of 17 through 40,000](../README.md#a-middle-range-that-must-recur) conditional on the previous height and frequency estimates. No height file is used here.

[The integer recursion](certify.cpp) stores values in units of $10^{-9}$. It validates a proposed square root by both adjacent integer inequalities and performs all subsequent rounding in the prescribed direction. Every value is checked against $100\cdot10^9$ units. The largest possible sum of five rounded roots is $5\cdot316227767$, whose square is below $2.51\cdot10^{18}$. All sums, products and ratio numerators fit in unsigned 64 bits.

At sizes one through three, take the largest values at each size by inserting into a list of length three. The objective at fixed size increases in each entry, including with directed rounding. First test plain continuation without any excluded symbol. Then, when stopping is possible, replace each marked entry by its maximum with the terminal value. At size three enforce the exclusion for incoming symbol 1 or 3. This exclusion governs stopping only. Use every available size-four set with its actual outgoing flags and the unique size-five set when present. The algorithm computes flag zero at all rows plus every flag generated by such a size-four choice. Together these are 788,226 row and flag pairs, closed under the recursion.

Starting from one, take three upward passes through 16 with a componentwise floor of 0.01. The fourth pass checks all ratios and the input bounds $0.01\le w_v\le2$. For 17 let $z$ be the result of two downward passes from one, without the floor. A third downward pass verifies the lower inequality. Restriction to any forward-closed set of reachable rows preserves this comparison. The minimum on positive coordinates among the 75,522 relaxed endpoint rows is at least 1.046292. All possible stops from the deep starts land in that set, so only its terminal coordinates can affect this restricted calculation.

For the physical endpoint test take $D$ equal to the 75,475 witnessed rows and set $z'_v=z_v$ on $D$, zero elsewhere. Recompute the full lower map, since dropping the 47 extra endpoints can change the result. The 75,472 positive coordinates satisfy
$$
T_{17}(z')\ge T^-_{17}(z')\ge1.034790\,z'.
$$
On zero coordinates this follows from nonnegativity. A stronger test starts at the indicator of $D$ and takes three downward passes, setting every coordinate outside $D$ to zero after each pass. For the resulting $y$, a fourth pass checks
$$
T_{17}(y)\ge T^-_{17}(y)\ge1.049296\,y.
$$

If $w$ is strictly positive on $D$, extend it by zero and take $a=\min_{y_v>0} w_v/y_v$. At a minimizing coordinate, monotonicity and positive homogeneity of the exact map imply $T_{17}(w)_v\ge1.049296\,w_v$. The same comparison applies when further terminal rows are admitted or the horizon is increased. It does not impose a common physical exterior on the intermediate choices.

## Replay

Use Python 3.11 or later, GNU C++17 with OpenMP, Bash and GNU core utilities. Supply the same walk file as in the [original replay](../degree.md#replay). From the repository root run

~~~sh
bash consistency/reversals/turns/returns/audit/replay.sh walk.txt
~~~

An optional second argument names a new output file for the smaller physical endpoint mask. It has 359,225 bytes in row order, each zero or one. The script verifies SHA-256 for both the walk and this mask and runs with two OpenMP threads. See the [recorded output](verified.log).

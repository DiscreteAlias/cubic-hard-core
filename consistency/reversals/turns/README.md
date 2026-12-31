# Consecutive turns must use shared sites

At unit activity consider the [stationary problem](../../physical/stationary.md) for the prescribed ordered recursion on induced cubic regions. Use the [ordinary potential](../../feasibility/ordinary.md) $V$.

At a source $v$, look at the next two steps $v\to i\to x$. Define $E$ by these conditions.

1. The source has four children and a nonzero incoming symbol.
2. The step to $i$ is a turn of symbol $j\ne0$. The row at $i$ has at most three children. At degree three it must lack exit 0 when $j=1$ and exit 3 when $j=3$.
3. The sampled exit $x$ at $i$ is also adjacent to another present child $k$ of $v$.

The first two conditions are exactly the [consecutive-turn jump](../jumps/README.md) $J_T$. The last condition requires an actual step to the opposite corner of an intact square. Both two-step paths exist. The ordered vacancy conditions on them can differ. The step into $v$ and both steps displayed above are turns. The turn into $v$ need not use the plane of the square.

## Results

At zero score [runs of five-child vertices](returns/five/pressure.md) of length at least two must start with frequency above 2.88%. Their [interior sum contracts](returns/five/README.md), while a [tube with a first completion](returns/five/tube.md) rules out uniformly bounding the complete-turn product on each path.

At zero score the [ten-path requirement](ten/README.md) forces frequency [above $1/60122$](transfer/README.md) even with at least six distinct sites and ten or more paths at the source. The [complete-turn bound](returns/whole/README.md) uses simultaneous occupation constraints on two routes to the same corner. It gives an [additional necessary condition](returns/whole/excess.md) on the product of factors along returns.

The [full five-site calculation](shell/full.md) requires at least six distinct visible sites for the event with frequency greater than $1/5258$. The [unrestricted pressure refit](shell/exceptions.md) exempts all 34 possible remote cutoffs. At those sources, the [entropy and joint odds estimate](shell/entropy.md) gives an explicit cost even when the later arm has zero response.

The [next completion](returns/README.md) of this event gives an equivalent mixing criterion. A [degree bound](returns/degree.md) handles all first returns within 15 steps together. Accounting for [unequal child contributions](returns/curvature.md) passes 16. Each calculation has a certified obstruction at the next length within its own relaxation. Using [the same occupation in successive calculations](returns/coupled/README.md) reaches 29 edges with [factor 0.9963](returns/coupled/audit/README.md), [sharpened to 0.996288](transfer/README.md#the-short-return).

**Improved interpolation.** The [forward walk check and sharper chord estimate](paths/review/README.md) give frequency above **$1/5258$** for the event at sources with at least nine two-step paths.

**At least five visible sites.** The [two-edge estimate](paths/README.md) forces a frequency above **$1/5268$** at zero score even when counting only $E$ at sources with at least nine two-step paths. On an ordinary lift each counted rise is at least 184,600. All sources with just two visible sites can be left unpenalized, including one-exit turns to a shared corner. At five visible sites, [the 366 one-exit choices](signed/five.md) split into 332 with forced response from the specified competing arm and 34 allowing a local cutoff under a remote perturbation.

**Updated frequency.** A [direct audit of the walk and interpolation](audit/README.md) gives $Q=0.9993$ with the same penalty $1/40$. The frequency exceeds **$1/5268$** even with both extra restrictions below. The original calculation at $Q=0.9994$ is retained for reproduction.

For a stationary law of score $\sigma$, sample the given conditional action at each visited state, then step according to that action. With this convention
$$
\sigma-\Pr(E)\log 40\le\log(0.9994).
$$
In particular **$\Pr(E)>1/6147$ at zero score**. This improves the old $1/7673$ bound even after requiring the corner to be used. The events are nested.

The [two-core comparison](outside.md) proves that **the frequency still exceeds $1/6147$ after requiring $V(v)\le-184320$** on a stationary lift carrying the ordinary occupation law. It uses shared exterior odds to sum the supported paths across the exceptional geometries.

The [three-step comparison](single.md) keeps the same lower bound after also requiring **at least one site at graph distance two besides the shared corner**. It gives an exact example where the unpenalized single step fails by a factor exceeding 30, even though summing the two routes removes the need for a penalty on the entire family.

The [independent core audit](cores/README.md) recovers the two exceptional cases using 22,528 shell profiles for each incoming symbol. It keeps both near-minimum rewards and increases the one-corner reward to $23/20$ in a single stationary inequality.

The [sharp physical lower bound](geometry/square.md) for the rise $V(i)-V(v)$ on $E$ is $184319.11684210\ldots$. Exact attainment has probability zero at zero score. The mean positive variation restricted to $E$ exceeds 29 per step at zero score. The [four physical minima](geometry/README.md) without the shared-corner condition are lower in some directions.

For the [signed optimizer](../../joint/flow.md) that would exist under failure of strong spatial mixing, let $z$ be the conditional probability of $E$ at the current state and let $a$ be its action. The [conditional response comparison](response.md) gives
$$
1-\max_i a_i\ge (17/659)z.
$$
This conclusion uses the same underlying ordinary and signed masses on the two paths. At sources of $E$ with $V>-184320$, the [exact split](geometry/square.md#the-two-branches) gives both action probabilities explicitly.

The [comparison of sibling blocks](signed/README.md) improves the coefficient to $3/49$. For [two visible sites](signed/two.md) the coefficient exceeds $0.25769$, with sharpness in a larger class of remote responses.

These results constrain the support and the action of a potential equality law. The exponential estimate below is for penalized paths. The existence of a stationary equality law, and hence strong spatial mixing at one on the full lattice, remains unresolved here.

## Recording the missing sibling

Use the [walk construction](../../../mixing/README.md#which-branches-are-impossible) with memory ten and extra words. [Compile](compile.cpp) the 1,507,392 nonempty raw labels into 359,225 classes preserving the last symbol and multiset of successors. Every transition has a target carrying the step symbol, and each row has distinct successor symbols. The compiler checks the final projection on every raw label, independently of how equivalence was found. Every subset of legal steps is permitted.

A [separate audit](audit_walk.sh) applies the [deleted-site test](../jumps/audit/README.md#checking-the-walk-without-relying-on-the-compiler-proof) to the memory-ten walk. It recovers a suffix for every label by breadth-first search and checks that every allowed transition preserves the suffix invariant. In the [recorded run](audit_walk.log) each of the 2,060,510 rejected transitions hits a site already missing in the moving coordinates. The audit also maps every raw label to the supplied quotient, checking equality of the sets of allowed symbols and agreement of every successor. Both calculations use the same hashed walk table. This checks the geometry and quotient separately from the height bounds.

Below the first edge, the five possible exits are $X,Y,-Y,Z,-Z$ in the current signed frame. Suppose the source satisfies condition 1. It lacks one symbol among the five. After a turn, the new $+Y$ is the old $X$. The new $Z$ is the remaining transverse axis, with a possible sign change. The directions to a shared corner in that frame are symbols $1,3,4$, with the direction of the missing sibling removed if it is among them. Exit 0 is straight. Exit 2 would need the missing back neighbor. Deleting the root and earlier siblings cannot delete the opposite corner, so both routes exist whenever the two siblings and their corner are present.

Use a flag $f$ at the child. Zero disables marking after a straight step or a source failing condition 1. The other flags record the permitted square directions below. Child exits still have to be present.

| Flag | Marked symbols | Bit mask |
|---:|---|---:|
| 0 | None | 0 |
| 1 | 1, 3, 4 | 26 |
| 2 | 3, 4 | 24 |
| 3 | 1, 4 | 18 |
| 4 | 1, 3 | 10 |

The compiler compares the flag formula with the original frame update, checking all 80 combinations of nonzero incoming symbol, missing exit and present step. Since the formula uses coordinates in the current frame it commutes with rotations and reflections.

## The marked path inequality

At each row let $y$ be the actual subset of legal children. Write $g_j$ for the new flag at child $j$ computed from this row and $y$. Let $I_j=1$ if this row satisfies the destination rule of condition 2 and the bit for exit $j$ is marked by the current flag. Otherwise $I_j=0$. Start with flag zero. Write
$$
t_j=-\log(1-p_j),\quad s=\sum_{j\in y}t_j,\quad
p=\frac1{1+e^s},\qquad t=\log(1+e^{-s}).
$$
Here the $p_j$ are the true ordered probabilities. The equalities follow by factoring the joint vacancy odds. There are at most five children, so $s\le5\log 2<3.47$. Every child has $1/33\le p_j\le1/2$, so $0.03<t_j<0.694$.

For each walk class and flag use a positive height
$$
U(t)=\min_{0\le k<71}(D_k+b_k t),\qquad b_k=(k-18)/16.
$$
The [integer verification](check.cpp) gives, simultaneously on every row, flag and nonempty subset, with $\beta=1/40$ and $Q=0.9994$,
$$
p\sum_{j\in y}\beta^{I_j}U_{j,g_j}(t_j)\le Q U_f(t). \tag{1}
$$
Here the left subscripts denote the corresponding successor classes. For a path with $n$ steps, the marks count the $n-1$ successive pairs realizing $E$. Iteration bounds the sum of the path weights $\prod_{a=0}^{n-1}p(x_a)$ times $\beta$ to this count by $C Q^n$ for an absolute height ratio $C$. This is pointwise. If a state omits the memory-ten labels use the labels from one finite physical approximant on the required prefix. The inequality after iteration no longer contains auxiliary labels.

For completeness, given a starting state generate the path using the mean action conditional on each full state. This preserves the stationary marginal and can only increase expected action entropy. Log-sum over paths, then the entropy chain rule and stationarity give
$$
n\sigma+(n-1)\Pr(E)\log\beta\le\log C+n\log Q .
$$
Divide by $n$ and take the limit. The integer comparison $40\cdot9994^{6147}<10000^{6147}$ proves the claimed strict frequency. The same calculation gives exponential decay of the **unpenalized** path sum restricted to paths with at most $n/6147$ occurrences of $E$. The rate is at most $Q\,40^{1/6147}<1$.

## Details of the integer proof

The [subset enumeration](refine.h) separates cases where the current row meets the destination test from all other cases. The latter case is independent of the current flag. On each subset that is not a destination, the outgoing flags may differ by child. On a destination the outgoing flags are zero, since it has at most three children.

To use one common slope $b_k$ against the sum $s$, replace a marked child's intercept by
$$
\beta D_{18}-b_k
\begin{cases}
0.694& b_k<0,\\
0.03& b_k\ge0 .
\end{cases}
$$
Adding $b_k t_j$ to this intercept bounds the penalized child height because $D_{18}$ is its horizontal line. On unmarked edges keep the corresponding intercept $D_k$. In each group take the maximum over subsets of the sum of these intercepts, separately at every slope. Hence each resulting line $A(s)$ bounds the required sum of weighted heights for **every** subset in that group. No optimality assumption on either the grouping or the choice of slope is needed.

At scale $10^8$ the marked intercept rounds the division by 40 up. For each group and cell of width $1/200$ the code chooses one line by a midpoint comparison. At each endpoint take the maximum of zero and the incident bounds from all applicable groups. Multiply by an upper bound on $p$, round up and add 800 units. The [rational grid](../gates/grid.py) supplies upper $p$ and lower $t$, the latter within two units. On the parent side evaluate all lines using the lower convex hull of the pairs $(k,D_k)$. As $t$ decreases, the minimizing slope index can only increase. At scale $16\cdot10^8$ subtract 36 units to cover the downward error from any negative slope. Check that the resulting lower bound multiplied by $Q$ covers the upper bound. Even on a row without exits the endpoint test requires positivity.

The parent height is uniformly positive throughout by concavity in $t$, the endpoint reserve and monotonicity of $t(s)$. For a parent line $D+bt(s)$ use the portion of a cell on which the chosen child line $A(s)$ is nonnegative. There
$$
[pA-Q(D+bt)]''=p(1-p)\big[(1-2p)A-2A'-Qb\big]\ge-2.4375.
$$
Both slopes are at most 3.25. At the ends of this portion the expression is at most $-0.000008$, using parent positivity with the same reserve at any zero of $A$. The possible excess over the chord is at most $2.4375/(8\cdot200^2)<0.000008$. This proves (1) throughout. Where the bound is negative, positivity suffices.

Every intercept before the marked-edge adjustment is checked within $[-2,2]$ and every horizontal intercept is positive. Adjusted intercepts also have magnitude below two. At scale $10^8$ the positive cell bounds are at most $23\cdot10^8$ since $10+3.25(3.47)<23$. The rounded multiplication uses at most $2.31\cdot10^{17}$. Differences for the hull, parent lines and cleared comparisons fit signed 64-bit integers. The sentinel $-100$ is only used to recognize absent groups.

## Reproduction

Use GNU C++17 with OpenMP, Bash, Python 3.11 or later and GNU core utilities. Allow at least 3 GiB of free memory and 600 MiB of temporary disk. The walk and grid hashes are checked. The [numerical search](propose.cpp) supplies candidates only. The checker can increase failing intercepts in synchronous sweeps before a mandatory final read-only verification. Different floating-point proposals must still pass all exact tests. Large tables are regenerated locally.

~~~sh
bash consistency/reversals/turns/audit_walk.sh
bash consistency/reversals/turns/replay.sh
python3 -IB consistency/reversals/turns/response.py
python3 -B consistency/reversals/turns/geometry/verify.py
python3 -B consistency/reversals/turns/geometry/sharp.py
python3 -B consistency/reversals/turns/geometry/square.py
python3 -B consistency/reversals/turns/geometry/single.py
~~~

The [walk replay](verified.log) covers 6,077,036 nonempty subsets. After taking maxima it checks $359225\cdot5\cdot694=1,246,510,750$ row, flag and grid-cell combinations. The [signed checks](response.log) are separate finite tests of the general comparison.

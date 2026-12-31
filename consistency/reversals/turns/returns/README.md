# From a shared-corner turn to the next one

For a different stopping rule, the [five-child pair estimate](five/windows.md) gives a discounted factor of $1/0.89$ at rate 0.9925. The [500-step bound fails](five/failure/README.md) in that same height, and [adjusted weights](five/adjusted/README.md) give a sufficient test on lengths 8 through 500. A [physical calculation](five/eight/README.md) rules out the proposed separate allowance. The bounds for the two events use different operators.

At activity one use the [six-site event](../shell/full.md) $E=E_{9,6}$ with the prescribed orders. Each occurrence consists of a source, a turning arm and a shared exit. The source has four children, a nonzero incoming symbol, at least nine two-step paths and at least six visible sites. The arm has at most three exits, with the degree-three restrictions in the linked definition. Count a completion on reaching the shared exit. A gap is the number of edges between two successive completions. Two occurrences cannot overlap in an edge, since the arm has at most three children and a source needs four.

The [endpoint comparison](../transfer/README.md) sharpens the short estimate to 0.996288 through 29 and reduces the sufficient middle interval to 30 through 19,300 in a new clipped weight. The [five-child estimates](five/pressure.md) force frequent short runs at zero score. A [physical tube](five/tube.md) rules out any constant bound on each individual complete-turn product.

**Further results.** The [coupled occupation test](coupled/README.md) and its [independent refinement](coupled/audit/README.md) prove contraction through 28 at 0.9846 and through 29 at 0.9963. The [clipped weight](clip/README.md) gives a tail below 0.000081 beyond 20,000 and [stronger gap bounds](clip/README.md#required-gaps-at-zero-score) than the next table. A bound of 0.0036 for gaps 30 through 20,000 in this same weight would suffice. A separate [quadratic cost](tangent/README.md) improves the one-step signed bound on 58,764 additional rows.

**Bounds from the degree and curvature calculations.** For a physical stationary law with score zero, the following frequencies are required. Frequencies are per step. In each row count a completion whose next completion is in the indicated range, with no intervening completion.

| Gap in edges | Fraction of completions | Frequency per step |
|---|---:|---:|
| 13 through 40,000 | $>1/300$ | $>1/1577400$ |
| 16 through 40,000 | $>1/4000$ | $>1/21032000$ |
| 17 through 40,000 | $>1/12500$ | $>1/65725000$ |

The three rows are nested. The upper endpoint 40,000 is a convenient tail bound. The [degree estimate](degree.md) contracts through 15 steps and provably fails at 16. A [curvature estimate](curvature.md) using the same walk information contracts through **16** and provably fails at 17. Both cutoffs apply only to the specified relaxations.

There is also an exact criterion for strong spatial mixing using successive completions. It leaves open the value of the full return operator at one.

The [all-length bounds](reference/README.md) give a weight with factor at most $1+\epsilon$ on physical regions for every $\epsilon>0$. A [full walk obstruction](reference/walk.md) and a [comparison on physical paths](reference/README.md#returning-to-actual-occupations) separate the effect of longer memory from changes of occupation.

The [complete-turn fit](whole/README.md) covers all 114,969 marked source masks and gives a [length-free contraction test](whole/README.md#first-returns-without-a-horizon) using the degrees along a return. At zero score, the [excess over a product threshold](whole/excess.md) would have to be positive on more than $1/1246$ of returns even when counting only gaps of at most 20,000. The unrestricted product bound remains open.

## The first-completion operator

Use actual finite recursion occurrences with at least five preceding steps, keeping the order, frame and walk row. Take all finite induced regions. This set is closed under passing to descendants. The depth restriction costs only a constant in uniform decay estimates. All operator bounds below are uniform over the entire set, even though any one finite tree terminates.

For a path $\gamma$ of $k$ steps from $s$ to $y$, write
$$
w(\gamma)=\prod_{j=0}^{k-1}p(s_j).
$$
Use true occupations in the ordered graphs, without the terminal factor. Sum over distinct paths, even when their terminal sites coincide. Define $R_k h(s)$ to be the sum of $w(\gamma)h(y)$ over paths whose **first** completion is at edge $k$, starting with no pending pair. Put $R=\sum_{k\ge2}R_k$. After each completion the next search starts anew. Products of $R$ therefore measure successive completions exactly. The sum is over all children and has no action probabilities.

**Criterion.** Strong spatial mixing at one holds if and only if there is a bounded function $h$ with $\inf h>0$ and a uniform $\eta<1$ such that $Rh\le\eta h$. Equivalently $\sup_s R^j\mathbf1(s)<1$ for some fixed $j$.

For the proof we first control the long tail and the unfinished paths.

## What the factor 40 buys

Use $q=99929867/10^8$ and the heights $U$ of the [complete five-site calculation](../shell/full.md). At a start with flag zero write $U(s)=U_{s,0}$. At block boundaries the current flag may be different. All heights lie between $3/10^6$ and $0.65$ by the [positive reserve and horizontal cap](../audit/README.md#flags-slopes-and-integer-comparisons). Use two edges on the exempt sources $S$ and ordinary marked steps elsewhere, as in that calculation. Use the infinite-horizon rule even when testing a shorter prefix. Missing continuations have weight zero.

At a block boundary with height $U_{\rm in}$, assign to each possible block of length $d=1,2$ the mass
$$
w(\text{block})\,40^{-I}\frac{U_{\rm out}}{U_{\rm in}}.
$$
Here $I$ is the actual ordinary penalty indicator and is zero on two-edge blocks. These masses sum to at most $q^d$ by the verified inequalities. Each ordinary penalty is a completion of $E$, since the preceding ordinary step started outside $S$. A completion can escape the ordinary penalty if its first edge was the second edge of a block. **Every completion still ends at a block boundary with flag zero.** Its last edge starts at a vertex with at most three children. It cannot be the second edge of a block since the source of that pair would belong to $S$, and it cannot start a block. The ordinary step from an arm of degree at most three always sends flag zero.

For each such missed completion one can thin its mass by another factor $1/40$. The resulting masses, with leftover probability sent to a cemetery state, give a killed process. Its probability of reaching the next completion at $y$ before death, summed over all lengths and with a terminal test $f$, is
$$
K f(s)=\frac{R(U f)(s)}{40 U(s)}.
$$
In particular the criterion above is equivalent to $Kf\le\eta f/40$ for some bounded, uniformly positive $f$ and $\eta<1$. This uses a weighted return probability. A large value on one state alone need not obstruct contraction.

Dividing each block mass by $q^d$ still leaves a sum at most one. First-completion paths are prefix-free in this block tree, so
$$
\sum_{k\ge2}q^{-k}R_k U(s)\le40 U(s). \tag{1}
$$
This yields a tail bound without summing a separate geometric estimate at every length. The total plain weight of length $n$ paths with no completion is at most $C_0 q^n$ uniformly. Indeed those ending at a block boundary obey this directly by telescoping. The others leave a single unmatched edge after a boundary at $n-1$, costing at most $5/2$. The uniform height bounds absorb the endpoints.

## Why this suffices for mixing

If $Rh\le\eta h$, sum over the number of completed searches and then over the length of the final unfinished segment. Their total plain path weight over **all lengths** is at most
$$
\frac{\sup h}{\inf h}\frac{C_0}{(1-\eta)(1-q)}.
$$
This gives a uniform response bound, also after the bounded initial segment. The [physical response criterion](../../../physical/response.md) gives strong spatial mixing. Conversely strong spatial mixing makes the total level weights $D_n(s)$ uniformly exponentially small in every order. Since $R^j\mathbf1(s)\le\sum_{n\ge2j}D_n(s)$, some power contracts uniformly. If $\sup R^j\mathbf1=\delta<1$, take $h=\sum_{a=0}^{j-1}R^a\mathbf1$. Equation (1) bounds each summand and $Rh\le h-(1-\delta)$, as required.

## A middle range that must recur

For $m=12,15,16$ the [integer checks](verified.log) give a function $h=h_m$ satisfying $1/58\le h\le1$ and
$$
R_{\le m}h\le r h,\qquad r=0.910,\ 0.992,\ 0.9972
$$
respectively. Here $R_I$ denotes the sum over lengths in $I$. Put $C=510000000$. Since $40\cdot0.65\cdot58/(3/10^6)<C$, (1) yields
$$
Rh\le Ch,\qquad R_{>40000}h\le C q^{40001}h<h/3000.
$$
With $J=[m+1,40000]$ use the following rational constants.

| $m$ | $r$ | $\rho$ | $b$ | $a$ |
|---:|---:|---:|---:|---:|
| 12 | 0.910 | 0.916 | $10^{11}$ | 300 |
| 15 | 0.992 | 0.993 | $10^{12}$ | 4000 |
| 16 | 0.9972 | 0.9976 | $10^{13}$ | 12500 |

In every row $r+1/3000+C/b<\rho$ and $b\rho^a<1$. Thus
$$
(R_{\le m}+b^{-1}R_J+R_{>40000})h\le\rho h. \tag{2}
$$
For a length $n$ path let $N$ count completions and $M$ count gaps in $J$. Iterating (2) gives a uniform bound $C_1(n+1)$ on the sum of
$$
w(\gamma)\rho^{-N}b^{-M}
$$
over all such paths. For each fixed number of completions, the weighted prefixes through the last one have bounded mass, by (2) and the two bounds on $h$. Each unfinished suffix has bounded mass by the no-completion estimate. The length from the initial state to its first completion counts once in the operator product and can be removed from $M$ at a cost of at most $b$. There are at most $n+1$ choices of the count.

The bounds apply on limit states by finite approximation, taking the discrete labels on each fixed prefix from a single approximant. For a starting state with insufficient past, omit a bounded initial segment, affecting the two counts by bounded amounts. Equivalently take the stationary distribution after five more steps. For fixed horizon the path sum uses only finite-depth data. No invariance of extra walk labels is required.

For a [stationary physical law](../../../physical/stationary.md) use its conditional mean action. The path entropy given the start is at least $n$ times the mean action entropy after averaging, by the chain rule and concavity. Divide the log-sum bound by $n$ and pass to the limit. The frequencies converge in expectation by stationarity, with at most 40,002 boundary positions for the gap test. Write $e$ for the frequency of $E$ and $g_J$ for the frequency of $E$ followed by a next completion at a gap in $J$. This gives
$$
\sigma+e\log(1/\rho)-g_J\log b\le0.
$$
At zero score $e>1/5258$ by the six-site theorem. Therefore $g_J>e/a$, proving all three rows. No independence of gaps or ergodicity is assumed.

## A sufficient estimate using the earlier weight

For the specific $h_{16}$ a uniform $R_{[17,40000]}h_{16}\le(24/10000)h_{16}$ would suffice, since $0.9972+1/3000+0.0024<1$. This is only a sufficient target. An upper bound on the short sum need not be close to its true value. The choice of weight and a hard split at 16 can both cost slack. The [local test for all lengths](bellman.md) instead fits the whole first return in one inequality using the same underlying exterior for all ordered prefixes. Its feasibility in a useful finite representation is open.

## Checks and improvements

The [separate block review](continuation/README.md) proves that a completed return can discard endpoints with no two-step continuation. This improves the three gap denominators to 208, 2753 and 8277 using the original short-return bounds. The [exact one-vertex calculation](local.md) shows why a sharper scalar maximization by itself is insufficient at horizon 17.

An [independent reconstruction](audit/README.md) checks the walk obligations, all constants for 16, both ratio bounds and the exact reachable terminal sets. The obstruction persists even on terminal labels individually realized by induced regions. The same restriction works for the [optimal single-vertex bound](local.md#restricting-the-terminal-support).

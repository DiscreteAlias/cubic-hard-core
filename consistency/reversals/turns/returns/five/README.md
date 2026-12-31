# Consecutive five-child sources

[Adjusted heights](adjusted/README.md) give 0.9738 through seven steps, 0.9875 through eight and 0.9970 through nine. The [joint pattern condition](adjusted/patterns.md) forces a gap of 8 through 500 between marks in a window with two different run types at zero score.

The [separate length allowances fail](eight/README.md) on induced graphs. One rectangular box defeats all eight original numerical targets even with arbitrary changes of height within the factor-two range.

The [unrestricted pair estimate](budget.md) gives a factor of $25/24$ through 500 and at all lengths in a height with spread at most 1.462227.

The [switching theorem](isolated.md) forces changes between isolated full vertices and runs of two through six at zero score. It also allows arbitrary direct nonfull steps between longer runs if isolated vertices are excluded.

The [joint entry and exit bound](crossings.md) includes the preceding nonfull vertex and the first nonfull exit. The sum through runs of two to six full vertices has factor at most 0.86134, and the sum over all lengths from two onward has factor at most 0.92219.

The [independent suffix check](suffix.md) sharpens the run rate to 0.79836 and explains the initialization at a child of the graph root. The [length estimate](lengths.md) gives an exponential tail and mean below 5.98 at zero score. A [rectangular box](square.md) gives a large single-path product within 22 edges.

The [bounded run and pair-return estimates](windows.md) force short runs with both ends present. A [physical counterexample](failure/README.md) defeats the fixed-height test for full pairs, leaving an adjustable-height criterion open.

Work at activity one in a [physical ordered recursion](../../../../physical/stationary.md). Call an occurrence full if it actually has five children. Write $55$ for an edge joining two full occurrences. The five available symbols in a walk row are only a necessary condition for fullness.

**Theorem.** There is a uniformly positive bounded weight $H$ on full nonroot occurrences, depending only on two symbols and the actual occupation, such that
$$
 p_s\sum_{k:\,d_k=5} H_k \le 0.817765\, e^{-D_s} H_s
 \quad (d_s=5).
 \tag{1}
$$
Here $D_s\ge0$ charges displacements of the actual child occupations, including the side arms that cannot continue the run. Thus the **sum** over all uninterrupted $n$-edge runs of $55$, with path masses $\prod_{s\prec y}p_s$, terminal height $H_y$ and even the factor $\exp(\sum_{s\prec y}D_s)$, is at most $0.817765^n H_{\rm start}$. A separate [physical construction](tube.md) gives arbitrarily large products $G$ in the [complete-turn identity](../whole/README.md#a-weight-for-overlapping-pairs) before a first completion. Both estimates use actual induced regions.

For unrestricted paths a second weight gives a frequency of $55$ below $0.749$ at score zero using just 50 cases. The [walk and occupation tests](pressure.md) tighten the frequency to $(0.0646,0.5)$ and show that runs of length at least two average fewer than six vertices when sampled at their starts. Mixing remains open when isolated full vertices and longer runs interleave.

## All five arms see one exterior

Take a source $s$ reached by symbol $j$ from a nonroot parent of incoming symbol $i$. Use that parent's frame and the [specified order and rotations](../../../../../mixing/README.md#which-branches-are-impossible). The parent, its predecessor and the sites of **all** symbols before $j$ in order $i$ are gone. An originally absent site is gone as well. In the frame at $s$, let $N_k$ consist of the neighbors of potential arm $k$ other than $s$ and those gone sites. Write $U=\bigcup_k N_k$ and $A=\{k:|N_k|=5\}$. Only arms in $A$ can continue a run. This uses just the last two symbols, so it can overestimate availability.

Suppose $s$ is full. Write $k_0,\ldots,k_4$ for its ordered arms. Define
$$
 Z_b=\sum_{I\subseteq\{k_b,\ldots,k_4\}}
 2^{|U\setminus\bigcup_{k\in I}N_k|},\qquad
 \ell_{k_b}=1-Z_{b+1}/Z_b.
$$
Use the empty suffix at $b=5$. In the graph on the suffix and the whole available shell, $Z_b$ counts independent sets by occupied arms. Its ratio gives the occupation of the first remaining arm. A shared shell site appears only once.

For every actual ordered child occupation,
$$
 1/33\le \ell_k\le p_k\le 1/2.
$$
Indeed, freeze the exterior of the arms and shell after deleting $s$ and earlier arms. No arm can touch this exterior. The conditioning and any extra holes leave a subset of $U$ unblocked. A deleted or blocked site of $U$ can be represented by a vacancy pin. All these sites are of opposite parity to the arms. By [signed association](../whole/planes/README.md#a-transfer-between-two-arms), pinning any of them vacant weakly increases each remaining arm occupation. This holds before averaging with the appropriate weights for each prefix. The universal lower bound uses at most five neighbors.

## The finite tests

Let $x_k=\sqrt{p_k}$ and
$$
 M(x)=\sqrt{1+1/\prod_k(1-x_k^2)}=1/\sqrt{p_s}.
$$
Use $H_s=w_{ij}\sqrt{p_s}$ with $2/5<w_{ij}<2$. In (1) the desired ratio without the cost is at most $b\cdot x/(w_{ij}M(x))$, where $b_k=w_{jk}$ on $A$ and zero elsewhere. The [rational check](runs.py) verifies the target $R=0.817765$ over the whole box $\sqrt{\ell_k}\le x_k\le1/\sqrt2$ in each of 25 cases.

For the second test use $H_s=w_{ij,f}\sqrt{p_s}$ with $f$ indicating actual fullness. Give a multiplier $3/2$ on $55$ edges. For each arm take the larger of $w_{jk,0}$ and, if $k\in A$, $(3/2)^f w_{jk,1}$. At a full source use the same box with these coefficients. Otherwise take the largest four coefficients, allowing arbitrary assignment of the actual children to them and padding with zero occupations. This dominates every subset of at most four. Use the box starting at zero. All 50 cases pass at $R=1.35465$. Iteration and the log-sum inequality give
$$
 \sigma+f_{55}\log(3/2)\le\log 1.35465
$$
for the stationary score $\sigma$ and edge frequency $f_{55}$. Indeed the weighted path sum grows at most as a constant times $R^n$. The first two edges may be absorbed in the constant, so neither an extra stationary mark nor a choice of past in a limiting tree is required. For fixed $n$ pass to limits of physical trees, use the entropy of the sampled path conditional on the initial tree, and divide by $n$. The [scalar check](runs.log) uses $1.35465^{1000}<(3/2)^{749}$.

## Recovering the signed costs

For either test the program proposes rational weights and points $y$. It verifies $b\cdot x<Rw(M(y)+g\cdot(x-y))$ on the box by maximizing the linear terms separately. Here $g_k=(M(y)-1/M(y))y_k/(1-y_k^2)$. Enclose all square roots by integer squares at scale $10^{13}$, using the lower or upper derivative according to the sign of the displacement. Only the final inequalities matter.

In the first test the components with $k\notin A$ have zero coefficient. The maximum of their linear term is at the lower endpoint. Keep the gain $g_k(x_k-\sqrt{\ell_k})$ from moving away from that endpoint. By the [Hessian estimate](../tangent/README.md), the quadratic remainder for $M$ is at least $\|x-y\|^2/(2\sqrt2)$. Since $M(x)\le\sqrt{33}$, $y_k>0.17$ on the omitted arms, $g_k\ge0.17/\sqrt2$ there, and $x_k-\sqrt{\ell_k}\ge(p_k-\ell_k)/\sqrt2$, we can take
$$
 D_s=\frac{\|x-y\|_2^2}{2\sqrt{66}}+
 \frac1{70}\sum_{k\notin A}(p_k-\ell_k).
$$
Indeed $0.17/(2\sqrt{33})>1/70$ and $1-D_s\le e^{-D_s}$. This is a one-sided cost for increasing the occupations of arms excluded by the common geometry. It uses no equality of conditional messages arriving at a shared site by different routes.

## Replay

From this directory use Python 3.11 or later.

~~~sh
python3 -IB runs.py
python3 -IB tube.py
~~~

See the [tangent results](runs.log) and [tube results](tube.log). Floating point only proposes the tangent data. Last digits of a reported slack can depend on rounding the proposal.

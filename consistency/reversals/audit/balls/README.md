# Independent check of the full two-ball exclusion

The exclusion in `consistency/reversals/outside.md` passes. At activity one take the specified ordered recursion below the first edge in finite induced subgraphs of $\mathbb Z^3$, or limits carrying their joint occupation laws. A state is **full** if it has all five forward neighbors and all seventeen visible sites at distance two. Write $V$ for the ordinary potential and $x'$ for the chosen child. Set

$$
K_h(x,x')=\mathbf1\{V(x)<h\le V(x'),\ x,x'\text{ both incomplete}\}.
$$

For every physical stationary law with zero score, the original claim is $\mathbb E K_h>1/14000$ for $-4000\le h\le0$. The independent calculation and a square argument below give

$$
\mathbb E K_h>1/13844\qquad (-6247\le h\le0).
$$

Consequently the expected positive variation on edges with both endpoints incomplete exceeds $6247/13844>0.45$ per step. These are necessary conditions. Existence of a zero-score law remains open.

## Local bounds

Let $l$ be the incoming symbol and $y$ the set of present exits, with $d=|y|$. Symbols $0,1,2,3,4$ mean $+X,+Y,-Y,+Z,-Z$ in the current frame. For an occupied neighbor mask $s$, use the polynomial value $\sum_{m\subseteq s} c_{l,d,m}$ with coefficients from `consistency/feasibility/drift.txt` and zero for missing entries. Its expectation is $V$.

Restrict to rows with $d>0$, since a leaf has no outgoing step. Given the exterior of the star, the possible configurations are the center alone and, with center vacant, every subset of the unblocked exits. All have equal weight. [The local check](local.py) enumerates these configurations directly.

| Rows | Cases including the choice of free exits | Bound |
|---|---:|---:|
| High, $d\le2$, or $d=4,l=0$, or nonexceptional $d=3$ | 634 | $V\ge0$ |
| Low, $d=4,l\ne0$ or $d=5,l\in\{0,3,4\}$ | 416 | $V\le-145613$ |

The exceptional degree-three rows have $l=1$ with exit 0 or $l=3$ with exit 3. Write $w$ for that exit vertex. Directly from the coefficients, $V\le17868-1477427\Pr(w\text{ occupied})$. For degree $k$ a site's odds equal the probability of vacating all its neighbors after deleting it. Each successive vacancy has probability at least $1/2$. Hence its occupation is at least $1/(1+2^k)$. Taking $k\le6$ already gives $V<-4000$.

**Extension using a square.** In fact $V<-6247$ on these rows. If $\deg(w)\le5$ use $1/33$. Otherwise let $r$ be the center and $q,q'$ its other exits. At least one, say $q$, is perpendicular to $w$ as seen from $r$. The diagonal $z=q+w-r$ is present since $\deg(w)=6$. Delete $w$ and its neighbors to obtain $G-N[w]$. There the degrees of $q,q'$ are at most four and five. In particular $q$ has lost both $r$ and $z$.

Divide the count with $w$ vacant by the count with $w$ occupied. Each occupied subset $T$ of its six neighbors contributes the probability in $G-N[w]$ of vacating all neighbors of $T$ there. For the 32 sets containing $r$ this requires both $q,q'$ vacant, with probability at most $(16/17)(32/33)$ by successive deletion. For the 16 sets omitting $r$ but containing $z$, use $16/17$ from $q$ alone. The remaining 16 contribute at most one each. Therefore

$$
\Pr(w\text{ occupied})\ge
\frac{1}{1+32(16/17)(32/33)+16(16/17)+16}
=\frac{561}{34369}.
$$

This proves the extended bound. Treat all exceptional degree-three rows as low.

## The conditional turn

On $(l,d)=(1,5)$ the exit order is $(0,2,4,3,1)$. Let $v$ be the probability that the center and exits 0 and 2 are vacant, and $u$ the probability that these vacancies hold and exit 4 is occupied. At each step the child law conditions on vacancy of the center and all earlier neighbors. Thus $p_4=u/v$ with $v\ge1/8$.

Symbol 1 is last in every preceding order. The old center and all its other neighbors are absent. Thus only the thirteen second-shell offsets with nonnegative first coordinate can remain. Condition outside the two-ball. For each **occupied** outer set, the check lists every compatible star configuration and sums its count, polynomial value and two event indicators. Summing these four totals over all occupied subsets of each free set gives the conditional data. Across all 8,192 free sets the minimum of

$$
5000000u-2300000v-9(V+4000)
$$

is $1850463/74>9(6247-4000)$. The inequality survives averaging and physical limits by linearity. Hence $V\ge-6247$ forces $p_4\ge0.46$.

For parent and ordered child probabilities $p,p_j$, write $S=\sum_j p_j$ and $R=p/(1-p)=\prod_j(1-p_j)$. To show $pS\le c$, bound $(S-c)R$ by $c$, the case $S<c$ being automatic. Arithmetic-geometric mean with $b=1-S/d$ gives

$$
(S-c)R\le (d-c-db)b^d\le ((d-c)/(d+1))^{d+1}.
$$

The check verifies the last expression is at most $c=c_d$ for $10^7(c_1,\dots,c_5)=(1715730,2117852,2299808,2403682,2470880)$.

For $a=p_4\ge0.46$, use $c=0.2332$ and $b=1-(S-a)/4$. Then

$$
(S-c)R\le (1-a)(4+a-c-4b)b^4\le(1-a)((4+a-c)/5)^5<c.
$$

Both maxima in $b$ follow by differentiation. The last expression decreases in $a$ since $1+c-6a<0$, so the rational check at $0.46$ suffices. Classify $(1,5)$ as low for $V<-6247$ and intermediate otherwise. Use this smaller cap only in the intermediate case. All $(2,5)$ rows are intermediate with their ordinary cap. Using $-4000$ instead throughout recovers the original classification.

## Walk and passage check

[The independent walk program](walk.cpp) carries missing sites in moving coordinates. The five orders in **symbols** are `04231, 02431, 20431, 03241, 03421`. On a turn $j$ from label $l$, new $X$ follows the step, new $Y$ is old $X$, and the remaining old positive axis gives new $Z$, negated for bit $5l+j$ of 32262998. Straight steps preserve the frame.

After one step the center, back site and earlier neighbors are absent. Record a forbidden word, including the preceding symbol, for a hit on this deleted set within ten further steps. For the extra words start with symbol 1 and record hits on its known deletions twelve steps later. During each search, stop on subsequent deletions and discard offsets farther than the remaining length. Every recorded rejection thus witnesses an impossible path. Completing the prefix tree by suffix links preserves this property. Start below the first edge with symbol zero and inherit the label on descent.

Start waiting. A low row arms the bit. A high row counts one passage if armed and then clears the bit. An intermediate row preserves it. After processing the row, additionally clear the bit on exits 1 and 2 if $l=0$ and the label permits all five steps and all five continuations of each.

A full state requires $l=0$, since a turn leaves the predecessor's back site missing at $-X-Y$. Each child of a full state has degree five because deleting earlier siblings leaves its forward neighbors intact. Therefore a full source triggers this extra reset on steps 1 and 2, while its other children have $V\le-145613$. A full destination itself has $V\le-145613$. Each counted passage has a subpath from the last low row to the counting high row with no reset edge. Its upcrossing of any indicated $h$ must have both endpoints incomplete. These subpaths are edge-disjoint.

Let $I$ indicate a passage counted at this row, $s$ the label, $e$ the bit before the row and $s_j,e_j$ their updates. With $t=1/10000$ and $Q=9993349/10^7$, the program checks

$$
c\,t^I\sum_{j\in y}W(s_j,e_j)\le QW(s,e)
$$

for every nonempty subrow, both bit values and both possible cases at $(1,5)$. Integer iteration proposes weights using maximal subsets. Verification loops over all 31 nonempty masks, skips illegal ones and sums each selected exit directly. The weights are positive and bounded by $10^{12}$. Even the rounded division numerator is at most $2470880\cdot5\cdot10^{12}+10^{16}<2^{64}$.

## Stationary conclusion without auxiliary random labels

Set $U=\sqrt{pW}$. Cauchy–Schwarz and $pS\le c$ give $pt^{I/2}\sum_j U_j\le\sqrt Q\,U$. For any fixed starting physical tree and length $n$, use a compatible label for the whole prefix through depth $n+1$, available from a single finite approximant. This includes both legal levels at the last processed row. Iterate on the $n$ strict ancestors. The actual count $K=\sum_{k<n}K_h(x_k,x_{k+1})$ dominates the passage count. Since $t<1$ and $U$ is uniformly bounded above and away from zero,

$$
\sum_{|\pi|=n} t^{K(\pi)/2}\prod_{k<n}p(x_k)\le A Q^{n/2}
$$

for a uniform $A$. This pointwise statement no longer contains labels.

Let $a$ be the possibly random vector of exit probabilities under the stationary law, with $H(a)=-\sum_j a_j\log a_j$ and $\mathbb E[H(a)+\log p]=0$. Using $b(x)=\mathbb E[a\mid x]$ as transition probabilities preserves the state and one-edge laws. Concavity gives $\mathbb E[H(b)+\log p]\ge0$. Apply log-sum to the displayed sum under the law of symbol paths given their starting state, then average. The entropy chain rule and stationarity give

$$
\frac n2\mathbb E K_h\log t
\le n\mathbb E[H(b)+\log p]+\frac n2\mathbb E K_h\log t
\le \log A+\frac n2\log Q.
$$

Divide by $n$, take the limit and use $\log t<0$. The exact test $Q^{13844}<t$ gives $\mathbb E K_h\ge\log Q/\log t>1/13844$. Integration gives the variation bound. On paths with $K\le n/13844$ the sum of the true path weights $\prod_{k<n}p(x_k)$ decays at rate at most $\sqrt{Q/t^{1/13844}}<1$.

## Replay

From this directory, with Python 3.10+, Bash and GNU C++17, run `bash replay.sh /path/to/cubic-hard-core`. Only the pinned coefficient file is read from the repository. The walk construction, weight search and verification use integer arithmetic.

| Check | Result |
|---|---:|
| Forbidden words | 815,248 |
| Nonempty labels | 1,507,392 |
| Two legal levels | 30,666 |
| Two legal levels with incoming zero | 30,662 |
| Nonempty subrows | 22,455,479 |
| Cases including bit and conditional variants | 44,958,294 |
| Weight range | 1 to 199,806,509,140 |
| Maximum ratio rounded up to $10^{-7}$ | 0.9993349 |

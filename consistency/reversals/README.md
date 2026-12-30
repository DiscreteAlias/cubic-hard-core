# Reversals forced by zero score

**Stronger result.** [Direct jumps](jumps/README.md) of at least 145,613 from four children to at most four children must occur with probability greater than $1/765$ in any stationary zero-score law. No five-child state is counted.

The [continued-square theorem](turns/README.md) requires an actual shared corner after a jump on consecutive turns. At zero score the frequency remains above $1/6147$ even for the [subevent with starting potential at most $-184320$](turns/outside.md). The [stronger subevent](turns/single.md) also requires at least two distinct sites at distance two from the source. The [direct pressure audit](turns/audit/README.md) improves the frequency for this subevent to greater than $1/5268$. The [two-edge estimate](turns/paths/README.md) keeps this last frequency with at least nine two-step paths, hence at least five visible sites, and raises the minimum guaranteed rise to 184,600.

Use the [ordinary potential](../feasibility/ordinary.md) $V$ on recursions below the first edge, at unit activity in finite induced cubic regions and their physical closure. Use the same prescribed orders. On each of the 3,596 edges from the earlier 795 templates, $V$ drops by more than 998. On the physical two-ball it can instead rise at an edge with incoming symbol 0 and outgoing symbol 2.

**Theorem.** Under every [stationary zero-score law](../physical/stationary.md), consider the true joint occupations at successive states $x,x'$. For every $-145000<h\le0$, each event

$$
 V(x)<h\le V(x'), \qquad V(x')<h\le V(x)
$$

has probability greater than **1/860**. The expected positive and negative parts of $V(x')-V(x)$ each exceed **168**. Even after excluding every edge with symbol pair $(0,2)$, upward crossings alone have probability greater than **1/100000**.

These conclusions hold on every stationary lift carrying the [ordinary joint occupations](../joint/README.md#carrying-the-common-exterior). They require no signed marks. Thus any equality law would need recurrent reversals of this potential away from the exhibited edge type. The theorem does not establish existence of an equality law or decide mixing.

A [separate calculation](match.md) uses the common star of two successive edges and gives a lower bound on mismatches even after exempting all edges incident to a full forward two-ball.

The [one-gate theorem](gates/README.md) uses the actual occupation probabilities to bound the contribution from a full two-ball with one exit site. Its [crossing consequence](gates/cross.md) combines both calculations.

A [third passage calculation](outside.md) forces upward crossings at each level from $-4000$ to zero away from **every** full two-ball, with probability above $1/14000$. It uses a tighter occupation inequality for a specific turn.

The analogous implication at [the other turn](turn2.md) is obstructed by a mixture that satisfies the interior flips and conditional positive association. A four-site conditional odds test excludes it.

Two independent reconstructions strengthen these results. The [walk audit](audit/balls/README.md) gives probability greater than $1/13844$ throughout $[-6247,0]$. The [occupation audit](audit/four/README.md) excludes the mixture using just two joint probabilities on three sites, even after averaging over exteriors.

With [exactly one missing visible second-shell site](holes/holes.md), there are 29 possible hole and exit pairs for crossing zero. Each can occur with arbitrarily deep continuation. At the last turn $(1,5)$ only **18** sets of present shell sites can give $V\ge0$, even allowing arbitrary exteriors.

At a five-child destination reached by $(0,2)$ with $V\ge0$, [conditional odds and a tangent inequality](odds/README.md) give $p\sum_i p_i<0.246486$. A [physical one-hole construction](holes/witness.md) gives a lower bound above 0.2452236.

## Two sets of rows

Let $l$ be the previous symbol, $y$ the set of present children and $d=|y|$. Use symbols $0,1,2,3,4$ in order for $+X,+Y,-Y,+Z,-Z$ in the incoming frame. Write $H$ for the union of the following conditions.

* $d\le2$.
* $l=0$ and $d=4$.
* $d=3$, except when $l=1$ with $0\in y$ or $l=3$ with $3\in y$.

Let $L$ consist of $d=4$ with $l\ne0$ and $d=5$ with $l\in\{3,4\}$. Set $L^+=L\cup\{d=5,l=0\}$. Then

$$
 H\implies V\ge0, \qquad L^+\implies V<-145000 .
$$

Indeed, condition on the occupations off the star of the current root. Of its children let $f\subseteq y$ remain unblocked. The conditional law is uniform over the root alone and the $2^{|f|}$ subsets of $f$ with the root vacant. Consequently the conditional expectation of the polynomial defining $V$ is

$$
 c_{l,d,0}+
 \frac{\sum_{\varnothing\ne S\subseteq f} c_{l,d,S}\,2^{|f|-|S|}}{1+2^{|f|}} .
$$

Use zeros for unlisted coefficients, including degrees below three. The [integer check](check.cpp) evaluates all $f$ in every indicated nonempty row with the [published coefficients](../feasibility/drift.txt). The inequalities pass to unconditional probabilities and their limits, since the finite check has uniform slack for $L^+$. A leaf cannot be sampled in a stationary law.

## Counting passages

Scan the states of a path in order, starting with a bit in the waiting state. At a low row, set the bit to armed. At a high row, count one passage if the bit was armed, then return to waiting. Leave the bit unchanged at intermediate rows. In the second test also return to waiting whenever the outgoing edge has symbol pair $(0,2)$, **after** processing the current row.

| Test | Low | High | Additional reset | $t$ | $Q$ | Cutoff $1/N$ |
|---|---|---|---|---:|---:|---:|
| Ordinary | $L$ | $H$ | None | 1/50 | 0.995440 | 1/860 |
| With reset | $L^+$ | $H$ | $(0,2)$ | 1/4000 | 0.999916 | 1/100000 |

Each counted passage contains a subpath from a low row to a high row. These subpaths are edge-disjoint. In the test with reset, no edge of such a subpath can have pair $(0,2)$ since the last low row setting the bit. Therefore every passage crosses every indicated level upwards. Between consecutive passages there is also a downward crossing. In the first test the low endpoints always have nonzero incoming symbol.

Let $C_n$ be the number counted on the $n$ strict ancestors of a path of $n$ steps. We prove

$$
 \liminf_{n\to\infty}\frac{\mathbb E C_n}{n}
 \ge \frac{\log Q}{\log t}>\frac1N.
$$

Stationarity makes each expected crossing count on all $n$ edges equal to $n$ times its one-step probability. The upward count is at least $C_n$ and the ordinary downward count is at least $C_n-1$. Each complete low-to-high passage also gains more than 145000 in total positive variation. The reverse passage has the same lower bound on negative variation.

## Walk certificate

Use the [memory-ten trie](../feasibility/walks.md#the-walk-labels) with extra words before quotienting. Each nonempty label $s$ determines the previous symbol. Every physical row $y$ is a subset of the legal exits at $s$ and the successor is $s_j=\delta(s,j)$. The same holds on any fixed prefix in the closure, by inheriting compatible trie labels from a finite physical approximant. No assumption of stationarity of the auxiliary labels is needed.

For each test the checker finds a positive integer weight $W(s,b)$ for every such label and either value of the bit $b$ before the row. Let $I$ be the indicator of counting at this row, and $b_j$ the next bit after stepping to $j$. For every nonempty subrow it verifies

$$
 c_d\,t^I\sum_{j\in y} W(s_j,b_j)\le Q W(s,b),
$$

where the [degree caps](../physical/review/README.md#4-auditing-the-original-constants) give $p\sum_j p_j\le c_d$ for the parent and child probabilities. In particular $10^7(c_1,\ldots,c_5)=(1715730,2117852,2299808,2403682,2470880)$.

With $u=\sqrt{pW(s,b)}$, Cauchy–Schwarz now gives $p\,t^{I/2}\sum_j u_j\le\sqrt Q\,u$. Summing the iterated inequality over paths gives

$$
 \sum_{|\pi|=n}\left(\prod_{k=0}^{n-1} p(x_k)\right)t^{C_n(\pi)/2}
 \le A Q^{n/2}
$$

for a uniform constant $A$, since $u$ is bounded above and away from zero. On paths with $C_n\le n/N$ the sum of true path weights therefore decays exponentially with rate at most $\sqrt{Q/t^{1/N}}<1$.

For the stationary claim, at each state sample its conditional action $a$ and then an exit according to $a$. Applying the log-sum inequality to the one-step bound gives

$$
 H(a)+\log p+\tfrac12 I\log t + \sum_j a_j\log u_j-\log u\le\tfrac12\log Q .
$$

Choose the initial trie label by taking the least compatible one for the entire depth-$n$ physical prefix. This is measurable from the starting marked tree and every subsequent label update is determined by the prefix. The log weights telescope in expectation. Stationarity and zero score cancel the first two terms at every step. Division by $n$ and passage to the limit give the claimed lower bound since $\log t<0$.

## Replay

Run `bash consistency/reversals/replay.sh` from the repository root with GNU C++17, Python 3, Bash and GNU core utilities. Use Python 3.11 or later for the conditional count. The three checks each cover 1,507,392 nonempty labels and 22,455,479 nonempty subrows at both bit values. Floating point proposes weights only. The final comparisons use signed 128-bit integers with weights at most $2\cdot10^{12}$ and products below $10^{31}$. The [script](replay.sh) also verifies $Q^N<t$ by integer arithmetic. See the [recorded results](verified.log).

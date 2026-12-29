# A stationary test for the remaining obstruction

At activity one, fix the [moving-frame orders](../../mixing/README.md#which-branches-are-impossible) below the initial vertex. The following reformulates the full-lattice question using the **actual recursion on induced regions**. It applies after arbitrary common pins have been reduced to deletions.

**Criterion.** Strong spatial mixing fails if and only if there is a stationary law of steps, defined below, with
$$
\mathbb E\left[-\sum_i a_i\log a_i\right]=\mathbb E[-\log p].
$$
Here $p$ is the true occupation probability at the current occurrence, or a limit of such probabilities, and $a_i$ gives the chance of choosing child $i$. The left side measures branching used by the law. The right side is the mean loss from multiplying the factors in the derivative. For every stationary law the left side is at most the right side.

Any law attaining equality must satisfy all of the following requirements.

* It uses rows with five available children more than 15.6% of the time.
* Its mean occupation probability is at least $1/5$.
* Its mean step in **fixed lattice coordinates** has Manhattan norm less than $0.292$.

These requirements are simultaneous. Finding a law satisfying just these three inequalities would leave the problem open.

## Which states are allowed?

At every nonroot occurrence of a finite physical recursion retain the entire descendant tree. Include absolute step directions, signed frames, previous symbols, the memory-8 walk label with extra words enabled, and true occupation probabilities at all occurrences. These are rooted trees with at most five children at each node. Allow every finite induced region, first edge and applicable frame. Let $X$ be the closure of these marked trees in the topology of convergence on every finite depth, with discrete marks eventually fixed and probabilities converging.

The space is compact by taking diagonal subsequences, using a separate symbol for a missing occurrence. The set of available steps at a node is locally constant. On the portion of $X$ where a step $i$ is available, rerooting at its child gives a continuous map $T_i$ back into $X$. All actual recursions shrink the remaining graph. Taking limits can give infinite trees. A limiting message obeys the local odds equation and $1/65\le p\le1/2$. The converse is not being assumed. The closure demands simultaneous approximation by physical finite recursions, a restriction much stronger than checking individual equations.

Take a law $\nu$ on pairs $(x,a)$ with $x\in X$ and $a$ a probability vector on the available steps at $x$. Leaves cannot be sampled. This set of pairs is compact since the availability marks are discrete. Stationarity means
$$
\int f(x)\,d\nu=\int\sum_i a_i f(T_i x)\,d\nu
$$
for every continuous function $f$ on $X$. All sums omit unavailable terms. A vector can assign zero mass to an available direction. Use $0\log 0=0$.

## Exact growth rate

Write $D_0=1$ and $D_{k+1}(x)=p(x)\sum_i D_k(T_i x)$. These are the [level sums](response.md) and are continuous for each fixed $k$. Put $M_k=\max_X D_k$ and
$$
g=\lim_{k\to\infty}\frac{\log M_k}{k}
=\inf_{k\ge1}\frac{\log M_k}{k}.
$$
Indeed $M_{j+k}\le M_jM_k$ by conditioning on the first $j$ levels. Splitting into blocks of any fixed length and a remainder proves the limit formula. Arbitrarily long straight regions give $M_k\ge65^{-k}$. The [physical covariance bound](../travel/README.md#many-disjoint-segments) gives $M_k\le(65/2)(2k+1)^3$ by continuity. Thus $g\le0$.

We claim the exact identity
$$
g=\max_{\nu\ {\rm stationary}}\int\left(\log p(x)-\sum_i a_i\log a_i\right)d\nu .
$$

For the upper bound take any positive continuous $h$ on $X$. Concavity of the logarithm and stationarity of $\log h$ give
$$
\int\left(\log p-\sum_i a_i\log a_i\right)d\nu
\le\int\log\left(\frac{p\sum_i h(T_i x)}{h(x)}\right)d\nu.
$$
For $s>e^g$ take $h=\sum_{k\ge0}s^{-k}D_k$. The defining limit makes this series uniformly convergent. Its numerator $p\sum_i h(T_i x)$ equals $s(h-1)$. Let $s$ decrease to $e^g$ to get the upper bound.

For attainment, take a maximizer of $D_n$. Starting there and with $j$ levels left, choose the next step with probabilities
$$
a_i=\frac{p(x)D_{j-1}(T_i x)}{D_j(x)}.
$$
The denominator is positive at every visited state before the last step. Let $\nu_n$ be the average of the laws of $(x,a)$ at the first $n$ steps. The imbalance in the stationarity identity for any $f$ is at most $2\|f\|_\infty/n$ by telescoping. At each visited state,
$$
\log p-\sum_i a_i\log a_i=\log D_j(x)-\sum_{i:a_i>0}a_i\log D_{j-1}(T_i x).
$$
Hence the objective for $\nu_n$ equals $\log M_n/n$. Take a weakly convergent subsequence of probability laws on the compact metric space of pairs. The objective is continuous, as are the stationarity integrands. The limit attains $g$ and is stationary.

Finally, $g<0$ gives uniform exponential decay below the first edge. The initial vertex costs at most a factor three. By the [actual-response criterion](response.md#passing-between-the-conditions) this suffices for strong spatial mixing. Conversely strong spatial mixing bounds the response uniformly in all induced graphs, giving exponential decay in every order and hence $g<0$. This proves the criterion.

## Numerical restrictions on an equality law

Let $d$ be the available child count. Entropy is at most $\log d\le\log 5$, so equality implies $\mathbb E\log p\ge-\log 5$. Jensen gives the mean probability bound.

In the upper-bound proof choose $h=\sqrt{p}$. The [degree caps](../aggregate/README.md#seven-weights-control-the-whole-tube) give a squared ratio at most $A=4(0.2403682)=0.9614728$ for $d\le4$, or $B=5(0.2470880)=1.23544$ for $d=5$. Thus an equality law with five-child frequency $f$ needs $(1-f)\log A+f\log B\ge0$. But $A^{844}B^{156}<1$, forcing $f>0.156$.

Now choose any $s\in\{-1,1\}^3$ and take the continuous weight from the [signed calculation](../travel/README.md#a-signed-walk-calculation). Its positivity and inequalities extend to $X$ by continuity. The ratio is at most $q/w$ with $q=0.924$ and $w=0.8$ on a negative incoming step relative to $s$, one otherwise. If $\theta$ is the probability of a negative step, stationarity makes it the same for the incoming and outgoing steps. Hence $0\le\log q-\theta\log(0.8)$. Since $q^{1000}<0.8^{354}$ we obtain $\theta>0.354$. The signed mean displacement is $1-2\theta<0.292$ for every sign vector, giving the claimed norm bound.

[Exact arithmetic](stationary.py) checks the numerical implications. The underlying row inequalities are proved separately in the cited calculations. A law on a larger state space with independent messages at the cut need not correspond to a law on $X$. To use a finite relaxation for a positive result, it suffices to bound the objective strictly below zero over every projected physical law.

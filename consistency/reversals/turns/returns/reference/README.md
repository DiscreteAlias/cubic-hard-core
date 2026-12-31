# All lengths at unit activity

For the [first-completion operator](../README.md#the-first-completion-operator) $R$ on actual induced regions, let
$$
r_*=\inf_{0<\inf h\le\sup h<\infty}\ \sup_s \frac{Rh(s)}{h(s)} .
$$
Three comparisons help locate the remaining difficulty.

| Domain | Occupations | Result |
|---|---|---|
| Physical regions | Actual | $r_*\le1$. We give a bounded weight for every target factor above one. |
| [Full memory-ten walk](walk.md) | An exact solution of the same local equations | Even factor 1.000039 is impossible. The expanding tree violates a physical condition within four edges. |
| Physical paths | The same reference occupations as on the full walk | A common weight gives factor at most $0.997443^2<0.9949$ over all first returns. |

The last comparison imposes more of the deletions from past steps. On actual regions it yields a necessary inequality on the gain from changing the occupations, including an entropy cost. **The strict physical inequality $r_*<1$ remains open.** It is equivalent to strong spatial mixing. We have no assertion that the infimum is attained.

## A polynomial bound for the true returns

Uniformly over all physical starts and integer $m\ge1$,
$$
\sum_{j=0}^m R^j\mathbf1(s)\le 3\cdot10^{13}m^3. \tag{1}
$$
Each path ending at a completion contributes at most once since its number of completions fixes $j$. The term for $j=0$ is the empty path.

First take paths with at most $6000m$ edges. There are at most $(12000m+1)^3$ lattice sites for their endpoints. For each single site $x$, even summing over **all** lengths and paths ending there, the [derivative identity](../../../../physical/response.md#a-derivative-with-no-cancellation) gives
$$
\sum_{\gamma:s\to x} w(\gamma)p_{\rm end}=
\frac{|\operatorname{Cov}(X_s,X_x)|}{1-p(s)}\le\frac12 .
$$
Here the covariance is in the start graph. All paths to $x$ have the same parity, each variance is at most $1/4$ and $p(s)\le1/2$. Each occurrence has at most five children, hence $p_{\rm end}\ge1/33$. The short contribution is at most $(33/2)(12000m+1)^3$.

For the longer paths, iterate [the prefix bound](../README.md#what-the-factor-40-buys) with $q=0.99929867$. The sum for $j$ returns with each path charged $q^{-|\gamma|}$ and terminal height $U$ is at most $40^j U(s)$. As $3\cdot10^{-6}\le U\le0.65$ and $40q^{6000}<1$, for $1\le j\le m$ the long part of the plain sum is at most
$$
\frac{0.65}{3\cdot10^{-6}}40^j q^{6000m}<217000 .
$$
Adding the bounds proves (1).

For any $\zeta>1$, take $x=\zeta^{-1}$ and
$$
h_\zeta=\sum_{j\ge0}x^j R^j\mathbf1.
$$
Partial summation in (1) gives $1\le h_\zeta\le1+1.8\cdot10^{14}/(1-x)^3$ since $(1-x)\sum_{m\ge1}m^3 x^m=x(1+4x+x^2)/(1-x)^3$. The identity $Rh_\zeta=\zeta(h_\zeta-1)$ proves $r_*\le1$. The upper bound on the weight diverges as $\zeta$ decreases to one.

## More deletions at the reference occupations

Let $p_i^\circ$ be the exact occupation at row $i$ in the [certified solution](walk.md#certifying-the-fixed-point) of the memory-ten walk. We use these values to compare paths, without assuming the solution is a physical occupation law. Put $c=0.997443$.

**One-step comparison.** On all physical recursion occurrences after the first root edge there is a positive integer weight $W$ between $10^6$ and $4\cdot2^{48}$ such that
$$
p^\circ_{i(s)}\sum_{s\to y} W(y)\le cW(s). \tag{2}
$$
The sum can use all common walk transitions, even those omitted by the region.

The [checker](physical.cpp) combines the [memory-ten walk](../audit/README.md#rejected-moves-and-marks) with the raw [memory-twelve trie](../../../../../mixing/README.md#which-branches-are-impossible), including its extra forbidden words. Each rejection is sound on physical paths. Start raw state 1 with memory-ten row 0, corresponding to the initial symbol 0. Keep an edge only when both tests allow it. A breadth-first search checks that every reached raw state $z$ has a single projected row $i(z)$, including on every edge to an already visited state. There are 20,376,419 raw states and 16,056,464 reached states. The statement concerns this reachable graph. It does not need every retained edge to be realizable. The label of an occurrence is determined by the ordered path from the root.

In the notation of the [fixed-point check](walk.md), let $a_i$ denote the dyadic proposal as a real number. Use
$$
b_i=(\lceil 2^{31}a_i\rceil+5)/2^{31}\ \ge\ p_i^\circ,\qquad H=2^{48}.
$$
The extra $5/2^{31}$ covers the $10^{-9}$ enclosure, also on the six frozen rows. Start $w_0(z)=\max(10^6,Hd_{i(z)})$. For $k=1,\ldots,32$ form
$$
v_k(z)=\left\lceil b_{i(z)}\sum_{z\to z'}w_{k-1}(z')\right\rceil,\qquad
w_k(z)=\max(10^6,v_k(z)).
$$
Use **$W=w_{31}$**. At step 32 the maximum of $\lceil10^8 v_{32}(z)/w_{31}(z)\rceil$ is 99,744,247, below 99,744,300. This tests the numerator before applying the floor. At every step the new values are checked below or equal to $4H$. Sums of five fit in signed 64 bits, and products for directed rounding use signed 128 bits. Thus (2) follows by positivity.

## Returning to actual occupations

For a path $\gamma$ of length $k$ write
$$
G(\gamma)=\sum_{u\prec\mathrm{end}}\log\frac{p(u)}{p^\circ_{i(u)}} .
$$
Use the same strict ancestors as in the actual path weight $w(\gamma)$. At each edge assign mass $p^\circ_{i(s)}W(y)/(cW(s))$. By (2) the outgoing sum is at most one. All first returns together form a prefix-free set, so
$$
\sum_{\gamma\ {\rm first\ return}} c^{-k}w(\gamma)e^{-G(\gamma)} W(y)\le W(s). \tag{3}
$$
Since $k\ge2$, the sum at reference occupations, omitting $c^{-k}$ in (3), contracts by $c^2=0.994892538249$. Also $-\log c\ge(1-c)+(1-c)^2/2>0.00256$. Thus the actual sum restricted to first returns with $G(\gamma)\le0.00256k$ contracts over **all** lengths by $(ce^{0.00256})^2<1$. The same calculation on a fixed level $k$ gives exponential decay for those paths.

One can charge for missing and low-weight continuations pointwise. At a nonleaf write
$$
S_s=\sum_{s\to y\ \mathrm{actual}}W(y),\qquad
Q_s(y)=W(y)/S_s,\qquad
\ell_s=-\log\frac{p^\circ_{i(s)}S_s}{cW(s)}\ge0.
$$
Then $p(s)W(y)/W(s)=cQ_s(y)\exp(g_s)$, where
$$
g_s=\log(p(s)/p^\circ_{i(s)})-\ell_s .
$$
Run the transitions $Q$ until a first return at time $\tau$ or a leaf. For any bounded positive correction $f$ the exact all-length target is
$$
\frac{R(Wf)(s)}{W(s)}
=\mathbb E_s^Q\left[\mathbf1_{\{\tau<\infty\}}c^\tau
  \exp\left(\sum_{j<\tau}g_{s_j}\right)f(s_\tau)\right]\le\eta f(s). \tag{4}
$$
The term is zero if a leaf occurs without a return. Existence of such $f$ bounded away from zero and $\eta<1$ is equivalent to strong spatial mixing by the bounds on $W$ and the [criterion](../README.md#the-first-completion-operator). This permits different corrections at the two ends and includes the high-gain paths. Even for the restricted result after (3) we may replace $G$ by the smaller $\sum g_s$, using the probability on paths in (4).

## A necessary gain at zero score

Every [stationary physical law](../../../../physical/stationary.md) of score $\sigma=\mathbb E[\log p+H(a)]$ admits a stationary lift carrying the two extra walk labels. Use the [compact lifting argument](../../../../joint/README.md#carrying-the-common-exterior) on the closure with both labels attached at every occurrence. The projection is onto by compactness and approximation. Start with a lift of the tree marginal, sample the conditional action law given the projected tree and move to the chosen child. All pair laws project to the given one. A limit of their time averages is stationary by telescoping against continuous tests. The argument needs no regularity of the conditional kernel. Equation (2) and the actual child sets persist on the closure.

At any sampled nonleaf, for the action $a$ on the actual children, relative entropy gives the exact identity
$$
\log p(s)+H(a)=\log c+g_s+\log W(s)
-\sum_y a_y\log W(y)-D_{\rm KL}(a\Vert Q_s).
$$
Stationarity cancels the two weight terms. In particular at score zero,
$$
\mathbb E\log\frac{p}{p^\circ_i}
= -\log c+\mathbb E\ell_s+\mathbb E D_{\rm KL}(a\Vert Q_s)
>0.00256+\mathbb E\ell_s+\mathbb E D_{\rm KL}(a\Vert Q_s).
$$
This is an averaged requirement on an equality law. No bound here rules it out. The [corner inequality](walk.md#a-physical-conflict) illustrates a joint constraint that can be used when bounding the gain over several steps.

The [signed test](shifts.md) writes the gain after a square-root correction as a linear expression in the changes of child log vacancies minus explicit nonnegative terms. The [17-site example](shifts.md#a-physical-test-at-a-source) defeats both one-step weights at a physical source.

## Replay

Use the [pinned walk table](../degree.md#replay) and run from the repository root with Python 3.11 or later, GNU C++17 with OpenMP, Bash and GNU core utilities. Allow 2 GiB of working memory.

~~~sh
bash consistency/reversals/turns/returns/reference/replay.sh walk.txt
~~~

The script checks [scalar constants](constants.py), certifies the [expanding walk](walk.cpp) and runs the [joint transition test](physical.cpp). It takes the memory-twelve compiler from the repository, omitting its standalone main function. It also checks the [signed test examples](shifts.py) and counts rows passing the degree inequality. Compare standard output with [the recorded log](verified.log). The compiler also reports trie sizes on standard error. The true-return bound (1) uses the earlier [five-site result](../../shell/full.md) in addition to the scalar comparisons.

The [independent reconstruction](audit/README.md) bounds the optimal one-step factor on the full reachable joint graph at the reference occupations between 0.99744216872 and 0.99744245333. The upper bound applies to all physical paths with the reference occupations. It gives a first-return factor at most 0.9948914477049692280889 on those paths.

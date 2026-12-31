# An expanding return with occupations fixed at every walk row

Use the 359,225-row [memory-ten walk](../../audit/README.md), keeping **every** allowed edge forever. Here and below, unfolding a finite directed graph gives one distinct tree occurrence per path. Allow real messages satisfying the exact local occupation equations. No assumption of a physical induced region or approximation by finite regions is made.

**Theorem.** This tree admits a solution of all the activity-one occupation equations such that no bounded positive weight bounded away from zero can satisfy
$$
R h\le1.000039\,h
$$
on all starts, even after a bounded initial segment is discarded. Here $R$ uses all [first returns](../README.md) to $E_{9,6}$. The two incident arms agree on the availability of every shared corner. Even a weight depending on the entire history cannot correct the expansion on this tree.

The same object violates a [necessary condition on the two conditional occupations](#a-physical-conflict) and fails to arise from a common physical region. The theorem obstructs an approach using local equations and pairwise corner **availability** alone.

## Certifying the fixed point

Write $i\to j$ for a walk edge, $a_i$ for an approximate occupation and $d_i$ for a comparison weight with maximum one. The [integer code](state.hpp) generates and checks these as dyadic rationals with denominators $B=2^{58}$ and $H=2^{48}$. There are 359,219 active rows with $1/25\le d_i\le1$. The other six have $d_i=0$ and are leaves or have one leaf child. Freeze their occupations at $1/2$ or $1/3$ respectively. There the approximation error is at most $5/B$. In formulas involving children, use these exact values on the frozen rows.

On active rows define $A_{ij}=a_i\mathbf1_{i\to j}$ for active $j$, with the norm induced by $\|z\|=\max_i |z_i|/d_i$. Put $\epsilon=10^{-9}$. The checks are
$$
1/40\le a_i\le1/2,\qquad
(1+595\epsilon)d\le Ad\le(1+598\epsilon)d,
$$
$$
\left|(1-a_i)\left(1+\prod_{i\to j}(1-a_j)\right)-1\right|\le140/B.
$$
Rounded products enclose the full product including frozen children. Set $u=1+598\epsilon$.

An approximate equation has to be converted to an actual solution. The matrix $A$ has norm slightly larger than one. To bound the inverse of $I+A$ the code tests one column, at row index $b=30521$ with indexing from zero. Applying each power with downward rounding gives
$$
A^k(d_b\mathbf e_b)\ge 0.0015d,\qquad k=10,11.
$$
Thus the two adjacent powers have a common contribution to each row. Subtracting the common mass before taking absolute values gives
$$
\left\|\frac{A^{10}-A^{11}}2\right\|\le u^{11}-0.0015<1.
$$
Average the two geometric sums of $(-A)^r$ with 10 and 11 terms. Multiplying by $I+A$ gives $I-(A^{10}-A^{11})/2$. In particular
$$
\|(I+A)^{-1}\|\le\frac{11u^{10}}{1-u^{11}+0.0015}<7500.
$$

Use coordinates $t=-\log(1-p)$, $\bar t_i=-\log(1-a_i)$ and
$$
F_i(t)=\log(1+\exp(-\sum_{i\to j}t_j)).
$$
Let $e=(140/B)/(1-140/B)<10^{-15}$. Then $|F_i(\bar t)-\bar t_i|\le e$. At the center the exact occupation output $1-\exp(-F_i(\bar t))$ differs from $a_i$ by at most $e$. Within the closed ball $\|t-\bar t\|\le\epsilon$, the child sum changes by at most $5\epsilon$. The logarithm of the logistic occupation is 1-Lipschitz in this sum. Hence the occupation output relative to $a_i$ differs from one by at most
$$
(5\epsilon+40e)/(1-5\epsilon)<6\epsilon.
$$
This also bounds each relative error of the nonzero entries of $-F'(t)$ compared with $A$. The map
$$
t\longmapsto t-(I+A)^{-1}(t-F(t))
$$
moves the center by at most $7500\cdot25e<\epsilon/2$ and has derivative norm at most $7500\cdot6\epsilon u<1/1000$ throughout the ball. It has a fixed point there. Denote its true occupation by $p_i^\circ$. We use the solution in this ball only. In particular $|p_i^\circ-a_i|\le\epsilon$ and at every active row
$$
\alpha=1+588\epsilon\ \le\ \frac{p_i^\circ\sum_{i\to j}d_j}{d_i}
\ \le\ \beta=1+10^{-6}. \tag{1}
$$

## From level growth to return growth

Use transition probabilities $P_{ij}=d_j/\sum_{i\to k}d_k$ on active edges. Paths following them stay active. For a path of length $n$ their probability multiplied by the product of the ratios in (1) equals its plain path weight times $d_{\rm end}/d_{\rm start}$.

Let $f(i)$ be the probability that the next two steps complete $E_{9,6}$ starting at $i$. The [walk checker](walk.cpp) forms the actual second shell in the moving coordinates. It groups coincident sites, checks that both arms offer the shared site and counts paths and distinct sites separately. It registers a shared exit only on a turning arm with the stated degree exceptions. It checks both the larger event ignoring the shell thresholds and the smaller event enforcing them. For each, averaging with $P$ and rounding outwards at each step gives
$$
0.014\le P^{32}f\le0.015
$$
at all active rows. These inequalities persist at larger powers. No invariant distribution is needed.

A fresh block of 34 steps has probability at least 0.014 of a completion on its last two edges. Thus the probability of avoiding completion for $n$ steps is at most $0.986^{\lfloor n/34\rfloor}$. Since $0.986\beta^{34}<1$, the plain unfinished weights on active paths are uniformly summable by (1). This also bounds first-completion sums on active paths.

Suppose the stated inequality held with $\eta=1.000039$. Restrict the returns to paths staying active. Sum the length-$n$ active path weights times $\eta^{-N}$, where $N$ counts completions. Splitting at the last completion and iterating the proposed inequality gives an upper bound $C(n+1)$, using the uniform upper and lower bounds on the weight and the bounded unfinished sum. All completions reset the test.

On the other hand, $\mathbb E N\le32+0.015n$. By (1) and Jensen the same sum is at least
$$
\frac1{25}\alpha^n\eta^{-32-0.015n}.
$$
This grows exponentially since $\log\alpha>0.015\log\eta$, an exact scalar comparison. The contradiction also works from an active state reached arbitrarily deep from row zero, which is active and always has an active successor.

## A physical conflict

From row zero the word `10214414311` reaches row 250353 in the walk. The source has incoming symbol 1 and children $0,4,3,1$ in that order. The first two reach the same corner via $0,4$ and $4,1$. Write $x,y$ for their two copies of that corner and $v$ for arm 4. This latter arm has exactly one exit, to $y$, and the pair through it satisfies $E_{9,6}$.

There is a contradiction in the geometry alone within four edges. On the route `0,4,2` the last step points back along the negative of the original 0 direction, so it returns to the site of $v$. After deleting the source and arm 0, this site has just one neighbor, the corner, by the mask of row 250354. The route has now deleted the corner too. Earlier siblings can only remove more sites. Thus the returned copy of $v$ must be a leaf. But its row 307788 has mask 26, giving **three** children. The messages themselves differ here by more than 0.023 since a leaf has occupation $1/2$ and three children of occupation at least $1/33$ give at most $32768/68705$.

There is also an occupation condition applying even without specifying this return to $v$. In any induced lattice region realizing the two arms and these exits the occupations obey
$$
p_x\le(1-p_v)p_y=\frac{p_y}{2-p_y}. \tag{2}
$$
To see this, delete the source and arm 0. In this common graph the corner's probability is exactly $(1-p_v)p_y$ because occupying arm 4 forces the corner vacant and the corner is its first exit. For the earlier route one further deletes the preceding exit of arm 0, a vertex on the same sublattice as the corner. This can only reduce the corner occupation. For example, the [signed covariance identity](../../../../physical/response.md#a-derivative-with-no-cancellation) gives nonnegative covariance of the two sites, proving the conditioning claim. The final equality uses the singleton odds product on arm 4.

The certified solution violates (2) by more than **0.092**. There is a boundary-independent test too. Start every row with $[1/33,1/2]$. Each update computes the odds product at the opposite endpoints and converts to occupations, rounding each product and quotient outwards at scale $10^8$. These intervals cover every assignment consistent to that many levels, even if messages at different occurrences of the same row are allowed to differ. At 62 updates, or 64 edges from the source, the lower bound on $p_x$ exceeds the transformed upper bound on $p_y$ by at least $58150/10^8$. At 80 edges the margin is at least $1008705/10^8$. Thus the whole all-children pattern is impossible for every induced-region continuation. The check does not require that the preceding word itself be physical.

## Numerical scope

All final decisions use integers. In the fixed-point test the largest rounded product uses fewer than 119 bits, with signed 128-bit intermediates. The two powers use downward rounding and their vectors are checked below $2H$ per coordinate. The transition averages are ratios of nonnegative sums using $d$ in units of $1/H$. With probabilities scaled by $10^{12}$ the numerators fit in 96 bits. The corner comparison uses signed 128 bits and its interval recurrence uses signed 64 bits. See the [replay](README.md#replay) and [recorded output](verified.log).

The [independent block test](audit/README.md) places the infimum return factor between 1.00003985 and 1.00003986. Its [three-edge conflict](audit/README.md#a-physical-conflict-within-three-edges) has a physical prefix through the preceding two levels.

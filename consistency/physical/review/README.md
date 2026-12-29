# A review of the stationary criterion at activity one

The [stationary criterion](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/consistency/physical/stationary.md) holds for uniform exponential strong spatial mixing on all finite induced regions of the cubic lattice. The state space requires joint approximation by physical recursion trees. The pressure identity itself works more generally, but the sign of the pressure and the implication from mixing use that approximation.

This review reconstructs the proof and sharpens the necessary conditions. Write $p$ for the current occupation probability, $f_5$ for the frequency of five available children and $\Delta$ for a step in fixed lattice coordinates. For the specified moving-frame orders below the first edge, any stationary equality law obeys the following **strict** inequalities.

| Input | Occupation | Five-child frequency | Displacement |
|---|---|---|---|
| Independent calculation below | $0.2263<\mathbb E p<0.2415$ | $0.205<f_5<0.821$ | |
| Using the repository's memory-8 walk graph | $0.229<\mathbb E p<0.2415$ | $0.236<f_5<0.800$ | |
| Assuming the signed row certificate | | | $\lVert\mathbb E\Delta\rVert_1<0.29155$ |

Each test also gives exponential decay of the total true path weight on paths violating its bound on the corresponding empirical average. These tests leave open whether an equality law exists. The signed row certificate is an explicit input to the last row only.

## 1. The exact physical derivative

Let $G$ be a finite induced subgraph of nearest-neighbor $\mathbb Z^3$. A random independent set $I$ has probability proportional to $\prod_{v\in I}\lambda_v$. Write $X_v$ for its indicator at $v$, $p_G(v)=\mathbb E X_v$, $t_G(v)=-\log(1-p_G(v))$ and $R_G(v)=p_G(v)/(1-p_G(v))$. Initially let the activities be positive. For any ordering $u_1,\ldots,u_d$ of the neighbors of $v$, put

$$
G_i=G-\{v,u_1,\ldots,u_{i-1}\}.
$$

The odds are $\lambda_v$ times the probability that all neighbors are vacant in $G-v$. Factoring this event in the stated order gives

$$
R_G(v)=\lambda_v\exp\left(-\sum_i t_{G_i}(u_i)\right).
$$

The graph strictly shrinks on each step. At activity one, $p_G(v)\le 1/2$ and $p_G(v)\ge 1/(1+2^d)$. We use $a=1/65$ throughout and may improve it to $1/33$ below the first edge because the back site has gone.

Differentiating the finite partition function and then the recursion with respect to $\log\lambda_w$ gives

$$
\frac{\operatorname{Cov}_G(X_v,X_w)}{1-p_G(v)}
 =\partial_w t_G(v)
 =p_G(v)\left(\mathbf1_{v=w}-\sum_i\partial_w t_{G_i}(u_i)\right).
$$

A site absent in a smaller graph has zero derivative there. Each term ending at an occurrence of $w$ at depth $k$ has sign $(-1)^k$ and magnitude $P(\pi)p_{\rm end}$, where

$$
P(\pi)=\prod_{j=0}^{k-1}p_j
$$

uses the true marginals at the strict ancestors on that path. All depths ending at $w$ have the parity of $\|w-v\|_1$. Thus all such terms add in absolute value, even across distinct deletion histories and across different depths. In particular

$$
A_G(v):=\sum_w|\partial_w t_G(v)|
 =p_G(v)\left(1+\sum_i A_{G_i}(u_i)\right)
$$

is independent of the orders chosen.

Let $D_k=\sum_{|\pi|=k}P(\pi)$ with $D_0=1$. For $k\ge1$, $w\ne v$ at every endpoint. Conditioning on $X_v$ gives

$$
|\partial_w t_G(v)|
=p_G(v)\left|\Pr(X_w=1\mid X_v=1)-\Pr(X_w=1\mid X_v=0)\right|
\le 1/4.
$$

Here and below we evaluate at activity one. Both probabilities are at most $1/2$ by deletion or forced vacancy. Since each endpoint factor is at least $1/33$, a single site accounts for at most $33/4$ in $D_k$. There are at most $(2k+1)^3$ sites. In particular $D_k$ has a uniform polynomial bound. This argument would fail if the factors in different branches came from unrelated exterior assignments.

## 2. Mixing and level sums

Strong spatial mixing (SSM) means a bound $C\rho^r$ with uniform $C<\infty$ and $0<\rho<1$ on the change of the queried marginal under two feasible assignments to the same pinned set. Here $r$ is the original graph distance to their disagreement set. Common pins are arbitrary.

* **SSM bounds $A$.** For $w\ne v$, the change under a single pin flip is $|\operatorname{Cov}(X_v,X_w)|/[p_w(1-p_w)]$. The remaining normalization $1/(1-p_v)$ is at most two. Summing the exponential bound over graph distances costs only polynomial shell volume. The diagonal term in $A$ is $p_v$.
* **Bounded $A$ contracts in every order.** If $A\le M$ uniformly, then $A\ge a$ and $p\sum_i A_i=A-p\le(1-a/M)A$. Telescoping over $k$ steps gives $D_k\le (M/a)(1-a/M)^k$.
* **One uniform choice of orders suffices for SSM.** Suppose $D_k\le C\rho^k$ in a chosen recursion on each rooted region. Every term ending at $w$ has depth at least $d_G(v,w)$. Including the endpoint factor gives $|\partial_w t_G(v)|\le C\rho^{d_G(v,w)}/[2(1-\rho)]$. The single-pin formula loses at most $1/[a(1-1/2)]$ in converting this to a change in $p_v$.

For the last implication, keep all other pin values fixed when changing one pin. Delete those fixed pins and the neighbors of the occupied ones. A forced query is constant. A pin that can take both values survives these deletions, and distances to it can only increase. For two feasible assignments, first turn off occupied disagreements of the first and then turn on those of the second. Every intermediate assignment is feasible by the independent-set constraint. The sum of the one-pin estimates is bounded by a constant times $\sum_{k\ge r}(2k+1)^3\rho^k$, exponentially small in $r$. A pinned query is immediate, and disconnected disagreements have no effect.

This verifies the two directions used from the [actual-response argument](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/consistency/physical/response.md). It also explains the fixed-block formulation. If every rooted region admits an $N$-level choice with $D_N\le\eta<1$, make that choice anew at each cut occurrence. Subsequent orders do not change any actual factor already used. The resulting $D_{jN+r}$ is at most $\eta^j3^r$ for $0\le r<N$. Conversely uniform exponential decay gives such an $N$.

## 3. Closure, stationarity and pressure

Use the [moving-frame orders](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing/README.md#which-branches-are-impossible) below the first edge. Take **all nonroot occurrences** in finite induced regions, retaining the entire descendant tree, its true probabilities, absolute step directions, signed frames, previous symbols and finite walk labels. A child inherits its marks. In particular rerooting never restarts the walk history.

Index the tree by finite words in five direction symbols. Give each coordinate either the isolated missing mark or a finite tuple of discrete marks and a probability in $[1/33,1/2]$. The countable product is compact and metrizable by a diagonal argument. Let $X$ be the closure of the physical trees in this product. Availability is locally constant. On the clopen domain where child $i$ exists, taking the corresponding subtree $T_i x$ is continuous and maps into $X$, by approximation with physical occurrences. The odds recursion and every fixed-depth bound above pass to limits by continuity. There is no assertion that local odds equations suffice for membership in $X$.

For example, if one keeps only the degree bound and odds equations, the full five-child tree admits a constant $p$ solving $p=(1-p)^6$. The solution exceeds $1/5$, so $D_k=(5p)^k$ grows exponentially. This example violates the physical polynomial bound and is excluded from $X$.

A pair $(x,b)$ consists of a state $x$ and a probability vector supported on available children. These pairs form a closed subset of $X$ times the five-coordinate probability simplex, hence a compact space. Leaves admit no vector. A probability measure $\nu$ on pairs is stationary if for every continuous $u$,

$$
\int u(x)\,d\nu=\int\sum_i b_i u(T_i x)\,d\nu.
$$

Omitted children contribute zero, and $H(b)=-\sum_i b_i\log b_i$ uses $0\log0=0$.

It is useful to prove the identity with a continuous real function $\phi$ added to the log weight. Put

$$
L_\phi h(x)=e^{\phi(x)}p(x)\sum_i h(T_i x),\qquad
D_k^\phi=L_\phi^k1,\qquad M_k^\phi=\max_X D_k^\phi.
$$

These powers are continuous. Arbitrarily long straight paths give a positive exponential lower bound for $M_k^\phi$. Positivity of the operator gives $M_{j+k}^\phi\le M_j^\phi M_k^\phi$. Splitting into blocks and a remainder therefore yields

$$
g_\phi=\lim_k k^{-1}\log M_k^\phi=\inf_{k\ge1} k^{-1}\log M_k^\phi.
$$


**Variational identity.** For every such $\phi$,

$$
g_\phi=\max_{\nu\ {\rm stationary}}\int\bigl(\log p+H(b)+\phi\bigr)\,d\nu.
$$


For the upper bound let $h>0$ be continuous. Applying concavity of the logarithm to $h(T_i x)/b_i$ over the positive coordinates of $b$, adding any omitted positive child weights on the right, and using stationarity of $\log h$ gives

$$
\int(\log p+H+\phi)\,d\nu
\le\int\log\frac{L_\phi h}{h}\,d\nu .
$$

The logarithm on the right is evaluated only at nonleaves. For $s>e^{g_\phi}$ take $h=\sum_{k\ge0}s^{-k}D_k^\phi$. The limit defining $g_\phi$ gives uniform convergence by comparison with a geometric series. Then $h\ge1$ and $L_\phi h=s(h-1)$, so the bound is at most $\log s$. Decrease $s$ to $e^{g_\phi}$.

For attainment start at a maximizer of $D_n^\phi$. With $j$ steps remaining choose child $i$ with probability

$$
b_i=\frac{e^{\phi(x)}p(x)D_{j-1}^\phi(T_i x)}{D_j^\phi(x)}.
$$

The denominator stays positive up to the last choice, since only children with positive remaining sums can be selected. Average the laws of the first $n$ pairs to obtain $\nu_n$. The stationarity defect for $u$ is the difference between its initial and expected final values divided by $n$. The objective equals $n^{-1}\log M_n^\phi$ by telescoping

$$
\log p+H+\phi=\log D_j^\phi(x)-\sum_{i:b_i>0} b_i\log D_{j-1}^\phi(T_i x).
$$

Probability measures on a compact metric space are weakly sequentially compact. Any subsequential limit is stationary and attains $g_\phi$ by continuity of the objective and stationarity integrands.

At $\phi=0$, the physical polynomial bound gives $g_0\le0$. A negative $g_0$ gives uniform exponential decay below the first edge. The initial vertex contributes at most $6/2=3$ and one shift of depth. Section 2 now gives SSM. Conversely SSM gives exponential decay in every order on every remaining graph, hence on $X$ at each depth, so $g_0<0$. Failure of SSM is therefore equivalent to existence of a stationary law with $\mathbb E[H+\log p]=0$.

For such an equality law, $\mathbb E\phi\le g_\phi$. A uniform bound on tilted path sums thus applies to the law even if the auxiliary weights used to prove it retain information outside the marks of $X$.

## 4. Auditing the original constants

Entropy is bounded by $\log5$, so $\mathbb E p\ge\exp(\mathbb E\log p)\ge1/5$. For $d=1,\ldots,5$ take

$$
10^7 c_d=(1715730,2117852,2299808,2403682,2470880)_d,\qquad c_0=0.
$$

The local odds relation and the arithmetic-geometric mean inequality give, with $y=(p/(1-p))^{1/d}$,

$$
p\sum_j p_j\le \frac{d y^d(1-y)}{1+y^d}\le c_d .
$$

Indeed the maximum of $(d-c_d-dy)y^d$ for $y\ge0$ equals $((d-c_d)/(d+1))^{d+1}\le c_d$, checked in integers. For $h=\sqrt p$, Cauchy–Schwarz gives $(L_0h/h)^2\le d c_d$. Thus with $A=0.9614728$ and $B=1.23544$, equality needs $(1-f_5)\log A+f_5\log B\ge0$. Since $A^{844}B^{156}<1$, the original $f_5>0.156$ follows.

Fix $s\in\{-1,1\}^3$. The [signed calculation](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/consistency/travel/README.md#a-signed-walk-calculation) supplies a positive bounded continuous weight $h_s$ bounded away from zero on physical trees, with $wL_0h_s\le qh_s$, $q=0.924$. Here $w=z=0.8$ for an incoming step negative against $s$ and $w=1$ otherwise. These properties extend to $X$ by continuity. Assuming this certificate, $\phi=\log w$ gives $\theta\log z\le\log q$, with $\theta$ the incoming negative-step probability. Stationarity applied to the incoming-direction mark makes this the outgoing probability as well. The original $q^{1000}<z^{354}$ is correct. In fact

$$
q^{40000}<z^{14169}
\quad\Longrightarrow\quad
s\cdot\mathbb E\Delta=1-2\theta<0.29155.
$$

Maximizing over all eight signs gives the norm bound. It concerns the norm of a mean vector. Individual steps have unit norm.

## 5. A uniform upper bound on the mean occupation

This bound works with arbitrary neighbor orders below the first edge. Set

$$
t=-\log(1-p),\quad r=\log((1-p)/p),\quad h=\min(t,2/5),\quad
c=0.2415,\quad \alpha=27/5.
$$

Since $\sum_j t_j=r$ and there are at most five children, $\sum_j h_j\le\min(r,2)$. The scalar estimate needed is

$$
p\min(r,2)<e^{\alpha(c-p)}\min(t,2/5)
\qquad (0<p\le1/2).
$$

The following rational polynomial check proves it. Put $s_0=0.11$, $u=1-2p$ and define

$$
E=\sum_{k=0}^{11}\frac{[\alpha(c-p)]^k}{k!},\qquad
T=\sum_{k=1}^{12}\frac{p^k}{k},\qquad
R=2\sum_{\substack{1\le k\le19\\k\ {\rm odd}}}\frac{u^k}{k}
+\frac{2u^{21}}{21[1-(1-2s_0)^2]}.
$$

The exponential remainder has even degree 12 with positive coefficient, so $E\le e^{\alpha(c-p)}$. Also $T\le t$. For $p\ge s_0$, the series of $\log((1+u)/(1-u))$ and a geometric tail give $r\le R$.

The script certifies positivity of $E$ on $[0,1/2]$. For each $J=T,2/5$ it verifies $JE-2p>0$ on $(0,s_0]$ and $JE-pR>0$ on $[s_0,1/2]$. In the first test for $T$ divide out the factor $p$. For a polynomial $\sum_{j=0}^n a_j x^j$ after affine change to $[0,1]$, its Bernstein coefficients are $\sum_{j\le i}a_j\binom{i}{j}/\binom{n}{j}$. Strict positivity of every coefficient suffices by the nonnegative partition of unity. Midpoint subdivision by successive pairwise averages leaves respectively $1,1,5,1,2$ verified intervals for these five tests.

Consequently $L_\phi h/h<1$ for $\phi=\alpha(p-c)$. The scalar bound has uniform slack by compactness on $[1/33,1/2]$. Thus $g_\phi<0$ and $\mathbb E p<c$ under equality.

## 6. Counting exits and weighting five-child steps

The independent calculation remembers only known deletions within radius three. This is an upper bound on available paths and does not require a physical extension for any abstract row.

A state consists of the previous symbol and a set of absent offsets in the incoming frame. Initialize with any previous symbol and only the back site absent. Directions $0,1,2,3,4,5$ are $+x,-x,+y,-y,+z,-z$. The five symbols $0,1,2,3,4$ designate directions $0,2,3,4,5$. For previous symbols in increasing order the five order strings are $05342,03542,30542,04352,04532$.

For each candidate exit whose site is not marked absent, add the current site and every earlier direction's site to the absent set. Each earlier neighbor was either deleted in this recursion or already absent. Translate to the child. On a straight step keep the frame. On turning with symbol $a$ from previous symbol $i$, use the step as the new $+x$, old $+x$ as new $+y$, and the remaining old positive axis as $+z$, negated when bit $5i+a$ of $32262998$ is set. Discard offsets beyond radius three. Induction shows that every retained offset really is absent along a physical path. Thus each physical row embeds as a submultiset of its abstract row and the child relation persists along all paths. Starting with just the back site covers starts arbitrarily deep in a recursion. Every fixed-length bound transfers to the closure.

Breadth-first enumeration yields 770 rows, with degree counts $0,5,17,121,344,283$ at degrees zero through five. A second calculation optionally uses the repository's memory-8 graph with extra words. It uses the same submultiset property, now from the sound forbidden-word construction and preservation of child multiplicities under the quotient.

For any such graph, first verify positive weights $V_i$ with $\sum_{j\in{\rm row}(i)}V_j\le\mu V_i$. The number of paths from any start is at most $(\max V/\min V)\mu^n$ at length $n$. Taking $\phi=-\log p$ gives $g_\phi\le\log\mu$ and therefore

$$
\mathbb E p\ge\exp(\mathbb E\log p)\ge1/\mu.
$$


For the frequency tests choose $t_*>0$ and verify positive weights $W_i$ satisfying, for every retained submultiset $S$ of size $d$,

$$
t_*^{\mathbf1_{d=5}}\, c_d\sum_{j\in S}W_j\le Q W_i.
$$

For fixed $d$ the largest $d$ child weights maximize the left side, with repetitions counted. With $h_i=\sqrt{W_i p}$, Cauchy–Schwarz and Section 4 give

$$
\left(\frac{p\sum_{j\in S}\sqrt{W_jp_j}}{\sqrt{W_i p}}\right)^2
\le c_d\frac{\sum_{j\in S}W_j}{W_i}.
$$

The tilted path sum for $\phi=\tfrac12\mathbf1_{d=5}\log t_*$ is therefore at most a constant times $Q^{n/2}$ by telescoping. Equality implies $f_5\log t_*\le\log Q$.

| Graph | $\mu$ | Lower test $(t_*,Q)$ | Upper test $(t_*,Q)$ |
|---|---:|---:|---:|
| 770 rows | 4.418 | $(0.782,0.9508)$ | $(2,1.7665)$ |
| 29,254 rows | 4.366 | $(0.795,0.94729)$ | $(2,1.741)$ |

For each stated cutoff $m/n$ the script verifies $Q^n<t_*^m$. The lower test has $t_*<1$ and forces $f_5>m/n$. The upper test has $t_*>1$ and forces $f_5<m/n$. Integer iteration only proposes weights. A separate final pass checks every retained degree at every row using integer arithmetic.

## 7. A finite-path consequence

Use $n$ steps starting at a nonroot occurrence. Compute empirical $p$ and five-child frequency over the $n$ strict ancestors, and use displacement divided by $n$ for the empirical mean step. For any one row of the opening table, the total $\sum_\pi P(\pi)$ over paths violating at least one of its strict inequalities is at most $C\rho^n$ for uniform $C<\infty$ and $\rho<1$.

* If the empirical mean occupation is at most the lower cutoff $l$, then $P(\pi)\le l^n$ by arithmetic-geometric mean. Counting paths gives rate $\mu l<1$.
* If the mean is at least $c$, the accumulated tilt of Section 5 is at least one, so its strictly contracting estimate applies.
* For a frequency violating either cutoff $b$, the accumulated tilt is at least $t_*^{nb/2}$. The rate is at most $(Q/t_*^b)^{1/2}<1$.
* A displacement of norm at least $0.29155n$ admits a sign vector with at most $14169n/40000$ negative outgoing steps. Counting incoming steps instead changes the count by at most one. Thus the product of the incoming weights is at least $z^{1+14169n/40000}$. The signed certificate gives rate $qz^{-14169/40000}<1$ and a union bound costs a factor eight.

A finite union preserves exponential decay. These estimates do not bound the mass remaining inside all the indicated intervals by a strict contraction.

## Reproduction and scope

Run [stationary_bounds.py](stationary_bounds.py) with Python 3.11 or newer and assertions enabled. The default run uses only the standard library. It checks the original scalar implications, the sharper signed implication, the polynomial proof and the independent graph.

~~~sh
python3 stationary_bounds.py
~~~

For the optional larger test, build the [walk generator](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing/walks.cpp) from the repository root.

~~~sh
g++ -std=c++17 -O2 mixing/walks.cpp -o walks
./walks 8 1 > E2.txt
~~~

Pass the resulting file as the sole argument to the script. With the graph beside the script this gives

~~~sh
python3 stationary_bounds.py E2.txt
~~~

The additional mode checks the [published digest](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing/graphs.sha256) and all numerical row inequalities. The proof of graph coverage for this mode is the repository's moving-frame construction. The script does not verify the separate signed table. The pressure identity, physical response reduction and independent occupation and frequency tests do not use that signed table.

# A necessary turn with at least nine two-step paths

At unit activity use the [prescribed orders](../../../../mixing/README.md#which-branches-are-impossible) and a [stationary physical law](../../../physical/stationary.md). At a vertex $v$ with nonzero incoming symbol and exactly four children let $d_i$ be the number of exits from child $i$ in its ordered recursion. Put
$$
D(v)=\sum_{i=1}^4 d_i,\qquad L=\{v\text{ as above with }D(v)\le8\}.
$$

Count an event $E_9$ on the sampled path $v\to i\to x$ when all these conditions hold.

* The source has nonzero incoming symbol, four children and $D(v)\ge9$.
* The step to $i$ has nonzero symbol $j$. We have $d_i\le3$. At three exits, symbol 0 must be missing for $j=1$ and symbol 3 must be missing for $j=3$.
* The chosen $x$ also touches another present child of $v$.

Thus $E_9$ is the [continued-square event](../README.md) with a restriction on **all four arms together**. Write $\sigma$ for the mean of $\log p+H(a)$ using the true occupation $p$ and the entropy of the action $a$ in nats. At each step sample the action conditional on the full state and then sample the edge.

The [full five-site calculation](../shell/full.md) also requires **six or more distinct visible sites** while retaining the frequency above $1/5258$.

A [separate interpolation analysis](review/README.md) sharpens the frequency below to **greater than $1/5258$** on the same endpoint checks. It also verifies rejected steps using a forward invariant.

**Theorem.** With $Q=9993/10000$ and $c=1251/1250$,
$$
\sigma-\Pr(E_9)\log 40+\Pr(L)\log c\le\log Q. \tag{1}
$$
In particular **$\Pr(E_9)>1/5268$ at zero score**. On a [lift carrying ordinary occupations](../../../joint/README.md#carrying-the-common-exterior), every such event satisfies
$$
V(v)\le-184600,\qquad V(i)-V(v)\ge184600.
$$
The expected positive variation contributed by these events alone exceeds $184600/5268>35$ per step. The constant 184600 is a lower bound on the rise. We have no sharpness claim for it.

Each visible second neighbor touches one or two arms. Indeed an axial displacement of length two has one intermediate site, and a diagonal displacement has two. Deleting earlier siblings on an ordered step deletes no such neighbor by parity. Hence $D$ counts paths with each visible site counted once per incident arm. The event in (1) requires **at least five distinct visible sites**. A source with exactly two visible sites, including a one-exit turn to a shared corner, always has $D\le4$. We can leave every such source unpenalized. They may still occur in a stationary law. In particular this does not rule out one-exit turns at larger shells or resolve strong spatial mixing on the full lattice at one.

For a [signed critical optimizer](../../../joint/flow.md) with conditional event probability $z_9$, the [sibling bound](../signed/README.md) gives $1-\max_i a_i\ge3z_9/49$. At zero score its mean restricted to $\{z_9>0\}$ therefore exceeds $1/86044$ (the expectation includes the indicator). The [joint four-weight calculation](../signed/named.md) separately forces a specified competing arm at a two-site source. At exactly five visible sites and nine paths [a remote perturbation](../signed/threshold.md) can give that competing arm zero response. The [five-site classification](../signed/five.md) shows this is possible for precisely 34 of the 366 labeled one-exit geometries in that remote-field class. The pressure proof below only needs the occupation recursion and the walk geometry.

## Two estimates for the same heights

The [marked walk verifier](../audit/README.md) uses 359,225 rows and five incoming flags. Each height is a function of the current occupation in the coordinate $t=-\log(1-p)$,
$$
U(t)=\min_{0\le k<71}(D_k+b_k t),\qquad b_k=(k-18)/16.
$$
Here $D_k$ denotes an intercept. It is unrelated to the path count $D(v)$. For a sum $s$ of child coordinates write
$$
P(s)=1/(1+e^s),\qquad T(s)=\log(1+e^{-s}).
$$
The ordered recursion gives $p=P(s)$ and $t=T(s)$.

We refit the intercepts to meet two tests at once. First we check the entire [ordinary marked inequality](../audit/README.md#flags-slopes-and-integer-comparisons) on these new heights. An ordinary step carries forward a flag specifying the candidate corners. It pays a factor $1/40$ if it completes the continued-square event from the preceding step, without testing $D$.
$$
p_v\sum_i 40^{-I_i} U_{i,f_i}(t_i)\le Q U_{v,f}(t_v). \tag{2}
$$
The check includes the 307-unit interpolation reserve, the horizontal cap $0.65$ and a uniform positive lower bound. We also recheck the [absent exits](../audit/README.md#checking-rejected-steps-directly-in-the-quotient).

Second, for **every** source in $L$ and **every** incoming flag $f$, verify the unpenalized inequality
$$
p_v\sum_i p_i\sum_{x\text{ exit of }i} U_{ix,0}(t_{ix})
\le \rho U_{v,f}(t_v),\qquad \rho=997/1000. \tag{3}
$$
This resets the flag after both edges. Heights at the same lattice site reached by different paths may use different rows and messages. Inequality (3) is valid even with independent terminal coordinates in the allowed interval.

## Bounding the arms

Here and below use units of $1/B$ with $B=10^8$. The integer [grid](../audit/grid.py) for $u=j/200$ gives an upper bound on $P(u)$ and consecutive integer bounds on $T(u)$, all in those units. The [program](blocks.cpp) uses this grid twice.

Fix an arm with $d$ exits and put $u=\sum_x t_{ix}$. Each $t_{ix}$ lies in $[0.030768,0.693148]$. For each $k$ add the $d$ largest flag-zero intercepts at slope $b_k$ among all legal successors. Denote this sum by $A_{d,k}$. Any line $A_{d,k}+b_k u$ bounds $\sum_x U_{ix,0}(t_{ix})$ from above for every subset of that size. Choose one such line $A(u)$ per cell by the midpoint heuristic of (2). Optimal selection is unnecessary. At a node take the maximum of zero and both incident choices.

For $h=0,\ldots,18$ set $\alpha_h=(h-6)/16$. Compute upper bounds $H_{i,d,h}$ on
$$
P(u)\sum_x U_{ix,0}(t_{ix})+\alpha_h T(u).
$$
For $d=0$ round $\alpha_h\log2$ upwards. Otherwise use the nodes $6d\le j\le\min(139d,694)$, covering the whole interval. On the part of a cell where $A>0$, the second derivative of $P[A]_++\alpha_h T$ equals
$$
P(1-P)\big((1-2P)A-2b_k+\alpha_h\big)\ge-(2\cdot3.25+0.75)/4.
$$
The lower bound also holds with $A<0$ and the derivative can only jump upward at a zero. Thus the excess above the chord is less than $600/B$, by the second derivative bound times $(1/200)^2/8$. The program includes this reserve, rounds the product up and takes the larger endpoint choice for the sign of $\alpha_h$.

The maximum over nodes is computed recursively. After removing the common rounding adjustment $\max(h-6,0)$ in sixteenths of a unit, the compared quantities have form $16w_j+(h-6)T_j$ with $T_j$ the decreasing integer lower bounds. The earliest maximizing node moves weakly left as $h$ increases. Its index for the middle slope therefore splits the node range for the lower and higher slopes, including that index on both sides.

## Combining the arms

For each legal choice of four children and each $h$, maximize $\sum_i H_{i,d_i,h}$ over $0\le d_i\le\deg_{\rm walk}(i)$ and $\sum_i d_i\le8$. A dynamic program starts with value zero at all budgets $0,\ldots,8$. For each arm it replaces the value at $m$ by the largest old value at $m-d$ plus $H_{i,d,h}$ for feasible $d\le m$. Descending $m$ preserves the old smaller budgets. Maximize over all omitted symbols to obtain $C_h$. Then for $s=\sum_i t_i$ each line
$$
W_h(s)=C_h-\alpha_h s
$$
dominates the sum in (3) before multiplication by $p_v$.

Since $t_i\ge\log(1+2^{-d_i})$, convexity and monotonicity give
$$
0.89<4\log(5/4)\le s\le4\log2<2.775.
$$
Use cells with endpoints $j/200$ between indices 178 and 555. Choose one $W$ per cell and take the maximum with zero and the other incident choice at each node. For every source line $D_k+b_k T(s)$ the function
$$
P(s)[W(s)]_+-\rho(D_k+b_k T(s))
$$
has second derivative at least $-(2\cdot0.75+3.25)/4$ off the zeros, with only upward derivative jumps. The required reserve is less than $400/B$.

The program compares with the smallest source intercept at each slope across all flags. It rounds the product up, adds 400 units, multiplies by $Q/\rho$ and rounds up once more. It then uses the parent comparison from (2) at rate $Q$. Passing this check implies (3) on the grid with reserve, hence throughout each cell. The [scalar check](scalar.py) verifies both interpolation losses, the grid limits and the final rational implications.

Each arm bound is in $[-B,5B]$ in grid units, checked before combining. Four-term sums fit signed 32-bit integers. The largest grid products are bounded by $30B^2$ and the parent comparisons by $10^{17}$ in absolute value. They use signed 64-bit arithmetic. The initial proposal and selective repair sweeps only generate candidate intercepts. The last sweep recomputes all arm estimates, tests (2) on all 359,225 rows and (3) on all 166,913 eligible rows and makes no repairs.

## Counting overlapping visits

Follow a path until fewer than two steps remain. At $L$ use (3) for two edges and reset the flag. Else use (2) for one edge, initially with flag zero. Every charged pair consists of two ordinary steps, the first starting outside $L$, so is in $E_9$. Charging the remaining $E_9$ pairs can only decrease the sum. Each block from (3) covers at most two visits to $L$, including a possible visit on its second step. The inequality $\rho c^2<Q^2$ pays both rewards. The last edge, if any, and the uniform upper and lower height bounds cost only a constant. Thus the sum over supported length-$n$ paths of
$$
\left(\prod_{j<n}p_j\right)40^{-\# E_9}c^{\#L}
$$
is bounded by $C Q^n$, uniformly in the starting state. Count visits at strict ancestors and pairs at the $n-1$ possible starts. In a physical limit take walk rows from a single sufficiently long finite approximant. The labels on the required prefix have a compatible choice by finiteness, and the recursion passes to the limit. Consequently even the unpenalized sum restricted to at most $n/5268$ occurrences of $E_9$ decays exponentially, since $40 Q^{5268}<1$.

The conditional mean kernel preserves stationarity. Its conditional path entropy is the sum of expected step entropies, at least $n\mathbb E H(a)$ after averaging over the starting state by concavity. The log-sum inequality for the displayed weights gives (1) upon dividing by $n$ and passing to the limit. At zero score, $\Pr(E_9)\ge(-\log Q+\Pr(L)\log c)/\log40>1/5268$.

## The cost of a large shell

Here we use the common exterior of the four arms. Write $M$ for the visible sites. For an independent set on the graph outside $v$, the arms and $M$, let $U\subset M$ denote the unblocked sites. With this exterior fixed, let $d(U)$ count interior configurations and let $N(U)$ sum the [potential polynomial](../../../feasibility/ordinary.md) over them. Set
$$
e(U)=N(U)+184600\,d(U).
$$
All exterior configurations have base weight one at unit activity. Summing $e$ over these configurations before dividing by the total count gives $V(v)+184600$.

Use coordinates $X,Y,-Y,Z,-Z$ in the source frame. On a turn the grandparent $-X-Y$ is absent. As in the [core count](../cores/README.md), encode each free site by its bit mask of contacts with the arms. Counting the occupied and vacant options for one free site either removes or retains its incident arms. At the end the center can be occupied once or vacant with any subset of the remaining arms occupied.

The [integer enumeration](charge.py) covers 17,664 free profiles for each incoming turn, allowing all sites other than the missing grandparent. Only the case with hole $Y$, incoming symbol 3 and free set
$$
A=\{Z-X,Z-Y,2Z,Y+Z\}
$$
has positive excess. Its contact masks are $8,12,8,8$ and $e(A)=41214$. For these same arms and incoming symbol set $z=-2Y$. For all 384 profiles containing $A$ the enumeration verifies
$$
e(U)\le41214-42500\,\mathbf 1_{\{z\in U\}}
-412800\,|U\setminus(A\cup\{z\})|. \tag{4}
$$

It suffices to treat exteriors with $A\subset U$, if any. Use the uniform distribution on **exterior configurations alone** subject to that condition. An additional visible site incident to $m$ arms has at most $6-m$ exterior neighbors. Deleting the occupied ones produces an exterior with that site free and preserves $A\subset U$. Each image has at most $2^{6-m}$ preimages, including itself. Thus the conditional probability of being free is at least $2^{m-6}$. For $z$, the neighbor $Z-2Y$ is already absent or vacant since $Z-Y$ is free. Hence the probability for $z$, if present, is at least $1/16$.

The four sites of $A$ account for five paths. At least four more paths are present. For each extra site other than $z$, the expected subtraction in (4) is at least $412800\cdot 2^{m-6}=12900m$ for $m=1,2$. At most one extra path uses $z$. By linearity, with no independence assumption, the expected subtraction is at least
$$
3\cdot12900+42500/16=41356.25>41214.
$$
All other exteriors have nonpositive excess. Thus $V(v)\le-184600$, also in the limit by continuity. The [destination sign](../geometry/README.md#conditional-counts-and-the-cost-of-continuing) gives $V(i)\ge0$, proving the claimed rise.

## Replay

From the repository root use Bash, GNU C++17, OpenMP, Python 3.11 or later and GNU core utilities. Allow about 3 GiB of free memory and 600 MiB of temporary disk for regeneration.

~~~sh
bash consistency/reversals/turns/paths/replay.sh
~~~

The [recorded run](verified.log) used the same walk and floating proposal as the [pressure audit](../audit/README.md), supplied as two positional arguments to skip regeneration. Neither the floating search nor the repair schedule enters the proof. The shell check can also run on its own.

~~~sh
python3 -IB consistency/reversals/turns/paths/charge.py
~~~

Set `EXPORT_HEIGHTS` to a new path to save the verified intercepts for the [independent read-only sweep](review/sweep.md). It requires about 487 MiB of additional disk.

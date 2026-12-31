# How often must a run of full vertices begin?

The [second numerical verifier](audit/README.md) tests all five final tables with an independent grid and adaptive chord bounds.

The [short-run theorem](windows.md) forces runs of two through six full vertices at frequency above $1/166$ per step. It also gives a separate first-return test at full pairs.

On a [stationary physical path](../../../../physical/stationary.md) at activity one call the vertex at time $t$ full when its actual number $d_t$ of children is five. Write $p_t$ for its true occupation. A **pair** ends at $t$ if $d_{t-1}=d_t=5$. A **start** is a pair with $d_{t-2}<5$. A **continuation** is a pair with $d_{t-2}=5$. Thus even a run of two full vertices has one start. A turn means the edge into the second vertex has nonzero symbol. The following are frequencies per step.

**Theorem.** At zero score all of these restrictions hold simultaneously.

| Event | Occupation at the second vertex | Frequency |
|---|---|---:|
| Pair | $[0.115,0.335]$ | $>0.0646$ |
| Pair turning into the second vertex | $[0.095,0.355]$ | $>1/65$ |
| Start | $[0.095,0.355]$ | $>0.0288$ |
| Pair | Any | $<1/2$ |

Intervals are inclusive. The lower bounds overlap. In particular the first and second rows do not require the same steps. A failure of strong spatial mixing would force a stationary path satisfying all these conditions. No such path law is constructed here.

## The cost of the common exterior

At a full occurrence let $N_k$ be the **actual** second-shell exit set of arm $k$ in source coordinates. Deleting earlier arms removes no second-shell sites. If the entire present second shell is unblocked, the occupation of the source is
$$
 p^*=\left(1+\sum_{I\subseteq\{0,\ldots,4\}}
 2^{-|\bigcup_{k\in I}N_k|}\right)^{-1}.
$$
This counts the ratio of vacant to occupied source configurations by the subset of occupied arms. Freezing any exterior deletes a common set of blocked shell sites and can only decrease the resulting source occupation. Thus $p\le p^*$. Equivalently, if $\ell_k$ are the ordered arm occupations in this unblocked graph, then [the signed comparison](README.md#all-five-arms-see-one-exterior) gives $p_k\ge\ell_k$. Integrating the logistic derivative between the two sums of negative log vacancies gives
$$
 p^*-p\ \ge\ \frac{32}{1089}\sum_k (p_k-\ell_k).
$$
Indeed the occupations stay between $1/33$ and $1/2$ and each negative log vacancy has derivative at least one in the occupation. We charge
$$
 W_t=(p_t-0.225)^2+0.004(p_t^*-p_t)\ge0 .
$$
The second term has a fixed sign across the actual joint exterior. It does not assume independent blockers or equal conditional occupations on two routes to the same site.

## Five pressure inequalities

Write $E$ for the event in a row including its occupation interval. Write $C$ for continuation. Give a factor $\alpha+W_t$ on $E$, a separate factor $\beta$ on $C$ in the last row, and one otherwise. The interval of radius $a$ is centered at 0.225. For the all-pairs row the interval is unrestricted.

| Event before interval test | $a$ | $\alpha$ | $\beta$ | $q$ |
|---|---:|---:|---:|---:|
| Pair | 0.110 | 0.89 | 1 | 0.9925 |
| Turning pair | 0.130 | 0.85 | 1 | 0.9975 |
| Start | 0.130 | 0.77 | 1 | 0.9925 |
| Pair | All | 1.27 | 1 | 1.1268 |
| Start | 0.193 | 0.709 | 1.09 | 0.9999 |

With $\sigma$ the mean entropy plus mean log occupation, **each** row gives
$$
 \sigma+\Pr(E)\log\alpha
 +\mathbb E[\mathbf1_E\log(1+W_t/\alpha)]
 +\Pr(C)\log\beta\le\log q . \tag{1}
$$
In the four rows with $\alpha<1$ the log correction is at least $\mathbf1_E W_t$ after including the indicator, since $\alpha+W_t\le1$ on $E$. The estimates are simultaneous and their supporting weights can differ.

To see the frequency implications, discard the nonnegative correction. When $\alpha<1$ and $\beta=1$, the condition $\alpha^u>q$ implies $\Pr(E)>u$ at score zero. For $\alpha=1.27$ use $1.1268^2<1.27$. For the last row let $S$ be the unrestricted start event. Then
$$
 \Pr(C)<4\Pr(E)\le4\Pr(S)
$$
because $0.709\cdot1.09^4>1$ and $q<1$. All [scalar comparisons](rates.py) are rational.

**Run length.** Sample a start under the stationary law. The conditional mean number of full vertices in its maximal run is **less than six**. In fact for each $j\ge1$ the probability of a start followed by at least $j$ more full vertices contributes to $\Pr(C)$ by translating the $j$-th such vertex to time zero. The translated events are disjoint since the most recent start is unique. Summing gives a conditional mean of at most $2+\Pr(C)/\Pr(S)$. One can do this with any finite number of offsets before taking a limit. There is no ergodicity assumption. The conclusion applies to runs of length at least two sampled at their starts, which differs from sampling a typical full site.

## The path estimate behind (1)

Use the [verified walk](../../audit/README.md) with 359,225 rows. Keep the preceding number of consecutive full occurrences capped at two, starting at zero. Denote that flag by $i$. It becomes $i'=\min(2,i+1)$ at all children of a full vertex and zero at the others. Write $m$ for the indicated multiplier at the current vertex. For each test [pressure.cpp](pressure.cpp) certifies heights
$$
 H_{r,i}(t)=\min_{0\le k\le15}\{w_{r,i,k}/B+kt\},
 \quad B=2^{24},\quad t=-\log(1-p),
$$
with $\lfloor B/10000\rfloor/B\le H\le12$, satisfying
$$
 m\,p\sum_{v\text{ actual child}} H_{r_v,i'}(t_v)
   \le q H_{r,i}(t). \tag{2}
$$
Use each child occurrence's actual ordered occupation both in its height and in the equation for its parent. No stationarity of hypothetical walk flags is needed.

Iterate (2) for $n$ steps. The sum of $\prod_{t<n}m_t p_t$ over all paths of length $n$ is at most $12Bq^n/\lfloor B/10000\rfloor$. This also holds on limiting trees. The occupation intervals in the discounted cases are closed, so the factor at a boundary is at most its lower limit. All finite geometric data stabilize and the other quantities are continuous. Alternatively (2) holds directly on each limiting row and interval.

Apply the log-sum inequality to paths sampled according to the stationary child kernels, conditional on the initial tree. The conditional path entropy is at least the accumulated mean step entropy, by the chain rule and concavity if a kernel is randomized at a fixed tree. The flag changes the counts by at most the first two terms compared with a stationary past. Divide by $n$ and pass to the limit to obtain (1).

The same estimates give exponential decay of the path mass on several restricted classes, uniformly on physical trees. For example if at most $0.0646n$ of the first $n$ charged positions are in the first event, use $q/\alpha^{0.0646}<1$. If there are at least four continuations per start, use the last row with $q=0.9999$, since the product of multipliers is then at least one. These are aggregate bounds even when some individual [complete-turn products](tube.md) are large.

## Verification of (2)

Exactly 115,654 rows allow all five children. The table reader recovers symbols from successor rows. The [frame rule](../../audit/table.hpp) places both steps in the source frame. A second-shell site is uniquely identified by its unordered pair of signed coordinate directions, with repeats allowed and opposite directions forbidden. For each arm take every legal exit, then compute the union size for each of the 32 arm subsets. This gives an upper bound on each corresponding actual union size. Thus the formula for $p^*$ on legal sets gives an upper bound $\bar p$ even when some legal edges cannot coexist. If $n$ is the total union size, $n\le17$ and the scaled vacant count is the sum of 32 terms $2^{n-|\mathrm{union}|}$. Round $\bar p$ upward to a multiple of $1/1000$.

Let $s=\sum_v t_v$ so $p=P(s)=1/(1+e^s)$ and $t=T(s)=\log(1+e^{-s})$. Use the [dyadic tangent grid](../coupled/README.md#tangent-test-over-the-entire-continuum) with cell width $1/16$ from zero to $7/2$. In a cell of midpoint $c$, write $z=s-c$ and
$$
 P^\#(s)=1/(1+(1+z)e^c),\qquad T^\#(s)=T(c)-zP^\#(s).
$$
At each endpoint the grid rounds $P^\#$ up at scale $2^{30}$ and $T^\#$ down at scale $B$.

Let $u$ be the upper value of $P^\#$ at the left endpoint rounded up again in units of $10^{-4}$. Throughout the cell,
$$
 (u-200)/10^4 \le p\le u/10^4,\qquad
 |p-0.225|\le r/10^4,\qquad r=\max(u-2250,2450-u).
$$
For the upper inequality use $e^z\ge1+z$. At the left endpoint $P^\#-P(c)\le1/124$ since $P(c)(1-P(c))\le1/4$ and $|z|=1/32$. Also $|P(s)-P(c)|\le1/128$. The sum with both upward roundings is less than 0.02.

When the pair condition applies and the cell lies inside the interval by this test, use
$$
 m^+=\alpha + (r/10^4)^2 +
 0.004\max(0,\lceil1000\bar p\rceil/1000-(u-200)/10^4).
$$
In discounted tests use one if the enclosure crosses the interval boundary or lies outside. This dominates the multiplier throughout the cell. Use $\beta$ on continuations in the last test. In the code the bonus argument zero copies the pair test to flag two, while 10000 or 10900 specifies a constant for flag two.

At each integer slope $j$ sum the child intercepts in the outgoing flag. In the nonfull case sum at most the four largest legal intercepts, which dominate every allowed subset by nonnegativity. In the full case use all five. For one common child slope $j$ on the whole cell and sum $A_j$ in unscaled units, require at both ends for **every** parent slope $k$
$$
 w_{r,i,k}/B\ \ge\ (m^+/q)(A_j+js)P^\#(s)-kT^\#(s).
$$
After multiplication by $1/P^\#$ the right comparison is affine. It is sufficient by the tangent lower bounds for $1/P$ and $T/P$ in the linked proof. The decreasing slope scan only selects a candidate.

The program rounds $(m^+/q)P^\#$ up on the same dyadic scale, then rounds the height product up at scale $B$. Intercepts are checked between $\lfloor B/10000\rfloor$ and $12B$. The sum with the slope term is bounded by $(60+15\cdot3.5)B<2^{31}$. Multiplier products use signed 64-bit integers with the scaled probability below $2^{30}$. The normalization step uses at most $4B$ times $12B$ plus the rounding term. The first 24 integer passes rescale the proposal. Later passes lift violated intercepts by the required amount plus 32 units. Acceptance requires a complete pass with every output at most its corresponding input before any update.

## Replay

Use Bash, GNU C++17, OpenMP, GNU core utilities and Python 3.11 or later. From this directory supply the [canonical walk](../degree.md#replay).

~~~sh
bash replay.sh walk.txt
~~~

With `EXPORT_PRICES="$PWD/prices" bash replay.sh walk.txt` the same script creates a new directory with the five accepted input tables in table order. Allow 330 MiB of additional space. Each file contains 359,225 rows, flags zero through two, and 16 intercepts per flag as native 32-bit signed integers, with the slope index varying fastest. The [hashes](prices.sha256) apply on little-endian machines. The [physical pair tests](failure/README.md) use the first table.

The [script](replay.sh) reconstructs the weights without a floating optimizer or a saved binary table and checks the [recorded output](verified.log). It depends on the earlier walk inclusion proof and the dyadic grid bounds. It does not require any of the nine-path fit data.

## Rounding check and correction

In the first version of this verifier the numerator for rounding the legal occupation cap used an offset of $z$ instead of $u+z-1$, where $u=2^n$ and $z$ is the vacant count. This could underestimate the cap by one unit of $1/1000$. It affected 46,211 rows. For example zero-based row 9 needs 427, while the original code gave 426. The corrected expression is $\lfloor(1000u+u+z-1)/(u+z)\rfloor$. All five tests have been regenerated with that expression.

The [second implementation](caps.py) places each legal destination in physical coordinates. It sums over occupied shell subsets by tracking their sets of blocked arms. A subset blocking $j$ arms contributes one configuration when the source is occupied and $2^{5-j}$ configurations when vacant. It uses negative floor division for the ceiling and compares every cap with the C++ output. This check is included in the replay.

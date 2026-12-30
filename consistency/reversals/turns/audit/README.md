# Direct verification of the marked walk and a stronger frequency bound

At unit activity use the [prescribed neighbor orders](../../../../mixing/README.md#which-branches-are-impossible) and a [stationary law](../../../physical/stationary.md#which-states-are-allowed). At each step sample the conditional action given the full state, then sample the edge. Equivalently, use the conditional mean action. Let $\sigma=\mathbb E[\log p+H(a)]$ for the original law, with natural logarithms. Write $Q=9993/10000$.

A pair $v\to i\to x$ realizes $E$ when all of the following hold.

* The source has nonzero incoming symbol and exactly four children.
* The first step has nonzero symbol $j$. Its destination has at most three children. At degree three, it lacks symbol 0 if $j=1$, and lacks symbol 3 if $j=3$.
* The chosen $x$ also touches another child of $v$.

Then
$$
\sigma-\Pr(E)\log 40\le\log Q.
$$
On a [stationary lift with ordinary occupations](../../../joint/README.md#carrying-the-common-exterior), restrict $E$ further to $E_*$ by requiring $V(v)\le-184320$ and at least two distinct sites at graph distance two from $v$. The [two exceptional source classes](../outside.md) are $S_z,S_t$. Let $T$ be the [four-child sources with nonzero incoming symbol and only one visible site shared by two children](../single.md). We obtain the simultaneous bound
$$
\sigma-\Pr(E_*)\log 40+\Pr(S_z)\log3+\Pr(S_t)\log5+
\Pr(T)\log(17/16)\le\log Q. \tag{1}
$$
In particular **$\Pr(E_*)>1/5268$ at zero score**, since $40\cdot9993^{5268}<10000^{5268}$. Every such jump rises by at least 184320 using the [destination signs](../geometry/README.md#conditional-counts-and-the-cost-of-continuing). Its contribution to mean positive variation exceeds $15360/439$ per step. The first inequality alone also bounds the unpenalized path sum restricted to at most $n/5268$ occurrences of $E$ by $C(Q\,40^{1/5268})^n$.

The checks below start from a walk table and candidate intercepts. They use no raw walk labels or original checker routines. The structural classification of $S_z,S_t$ remains the [local geometry result](../geometry/square.md#why-the-first-sharp-example-fails). Neither estimate excludes a stationary law of score zero.

## Checking rejected steps directly in the quotient

A row lists legal successors by index. Their incoming symbols identify the steps uniquely, which the [table reader](table.hpp) checks. Start in row zero at the first nonroot occurrence, with the back neighbor absent. In the current frame, symbols $0,1,2,3,4$ denote $X,Y,-Y,Z,-Z$. The five orders in these symbols are 04231, 02431, 20431, 03241, 03421 in order of incoming symbol. We retain the specified frame on straight moves. On a turn, the first two new positive axes are the step and the old $X$. The remaining axis has the prescribed sign.

The [backward calculation](absent.cpp) constructs one set of required absent sites $A_v$ for each row $v$. Put the offset of every rejected exit into its row's set. For each new requirement $z\in A_w$ and **every** predecessor edge $v\to w$, write $e$ for its step and $R$ for the matrix of new axes in the old frame. The site required absent at $w$ has offset $e+Rz$ at $v$. If this is the current vertex, its back neighbor or any earlier sibling direction, it is absent after the move. An earlier sibling is either already missing or explicitly deleted. In all other cases put $e+Rz$ into $A_v$.

The queue runs to exhaustion with $A_0$ empty. Therefore induction along any physical recursion path proves that all requirements hold, starting with the missing back neighbor. In particular no rejected exit is physical. The run discharges 412,340 rejected exits using 6,177,646 requirements, all of radius at most seven. The size guard in the program aborts on a large offset and never truncates a requirement. This proof allows all actual subsets and needs no minimality or equivalence claim for the quotient.

## Flags, slopes and integer comparisons

Each incoming flag is an exit mask from $0,26,24,18,10$. A source other than a nonzero-incoming four-child row sends zero. A straight step also sends zero. On a turn from a qualifying source, the [checker](certify.cpp) expresses the five child exit directions in the source frame and marks each that equals a different present sibling direction. These are exactly the directions to shared corners. The back neighbor is absent, and a sibling opposite the step would point back to the source. The remaining possibilities are symbols 1, 3, 4 of the new frame with at most one removed. Deleting the source and earlier siblings leaves any such corner intact by parity. Mark a step with exponent $I=1$ precisely when its symbol is flagged and the current row meets the destination test of $E$ on its actual subset. Set $I=0$ otherwise. Flags start at zero. Each charge counts one pair ending with that step.

Write $t=-\log(1-p)$, where $p$ is the true ordered occupation. For any actual subset $y$, let $s=\sum_{j\in y}t_j$. The ordered vacancy product gives $p=1/(1+e^s)$ and $t=\log(1+e^{-s})$. Each nonroot occupation lies in $[1/33,1/2]$ since there are at most five children and each vacancy probability is at least $1/2$. Hence $0.030768\le t_j\le0.693148$ and $0\le s\le3.47$.

For every row and flag put
$$
U(t)=\min_{0\le k<71}(D_k+b_k t),\qquad b_k=(k-18)/16.
$$
The following inequality holds with the appropriate successor row and outgoing flag at each child.
$$
p\sum_{j\in y}40^{-I_j}U_j(t_j)\le Q U(t). \tag{2}
$$

For an unmarked child use its intercept at slope $b_k$. For a marked child the outgoing flag must be zero since a destination has degree at most three. At each slope take the **least** of these 71 valid upper intercepts, rounded upward at scale $10^8$,
$$
\frac{D_r}{40}+\max_{z\in\{0.030768,0.693148\}}(b_r/40-b_k)z.
$$
Adding $b_k t_j$ then dominates the discounted height. This permits a different bounding line $r$ for each child and each $k$.

For each actual subset sum the intercepts at each common slope. Group destination subsets by incoming flag and all other subsets together, taking the largest intercept sum at each slope in each group. Every resulting line bounds the sum in (2) before multiplication by $p$ for all subsets in that group. For each cell of width $1/200$ choose a single line $A(s)$ in each nonempty group by a midpoint heuristic. No optimality is required. At a mesh node use the maximum $w$ of zero and the applicable lines from both incident cells. The test at every node is
$$
Q(D_k+b_k t)\ge p w+307\cdot10^{-8}\qquad(0\le k<71). \tag{3}
$$
This also checks rows without children. It gives $Q U\ge307\cdot10^{-8}$ on the whole interval by concavity in $t$. The horizontal intercept bounds every height above by $0.65$.

The [grid calculation](grid.py) encloses $e^{-s/16}$ by adjacent alternating partial sums through orders 23 and 24, then squares four times with outward rounding. It converts to $p$ by $x/(1+x)$ and sums $t=\sum_{k\ge1}p^k/k$ through 74. The tail is at most $2^{-74}/75$. At scale $B=10^8$ this gives $P\ge Bp$ and $T\le Bt\le T+1$. For node $j$ write $W_j=B w_j$ and $C_j=\lceil P_j W_j/B\rceil+307$. With $q=999300$ and $m=10^6$, (3) follows from
$$
16q B D_k\ge \max_j\{16m C_j-q(k-18)T_j\}+q\max(18-k,0).
$$
For $j'>j$ the difference of the two expressions in braces, later minus earlier, increases strictly in $k$ since $T_{j'}<T_j$. The earliest maximizing index is therefore nondecreasing. The checker scans all nodes for the middle slope, then recursively restricts the lower and upper slope ranges at a maximizing index, including that index on both sides. This checks every parent line without assuming a hull shape for the supplied data.

The input intercepts and discounted intercepts have magnitude at most $2B$ in integer units. Five-term sums fit signed 32-bit integers. A cell bound has magnitude below $23B$, so $P W\le 23 B^2$. The scaled parent comparison has magnitude below $5\cdot10^{16}$. All products and differences needing the larger range use signed 64-bit integers. Tentative sweeps may raise failing intercepts. A final independent sweep recomputes all groups and tests all rows without writing the heights.

## Interpolation in the parent message

Use $t$ as the interpolation variable on a cell $[L,R]$ of the $s$ grid. Write $\delta=1/200$, $p_0=p(L)$, $p_1=p(R)$, and $b=A'$. Then
$$
F(t)=p(t)A(s(t)),\qquad F''(t)=-(1-p)\big(A+b/p\big).
$$
Indeed $dp/dt=1-p$ and $ds/dt=-1/p$. The left endpoint test and the horizontal parent line imply $A(L)\le0.65/p_0$. Therefore $A(s)\le0.65/p_0+3.25\delta$ throughout the cell. Also $|\Delta t|\le p_0\delta$ and
$$
p_0^2\frac{1-p_1}{p_1}=p_0(1-p_0)e^\delta\le\frac14\frac{200}{199}.
$$
The possible excess of $F$ over its chord is bounded by
$$
\frac{|\Delta t|^2}{8}\sup(-F'')_+
\le\frac{\delta^2}{32}\frac{200}{199}
\left(0.65+3.25\delta/2+3.25\right)<307\cdot10^{-8}.
$$
Here $p_1\le p_0\le1/2$. The parent lines are affine in $t$, so (3) gives (2) over the full cell, including portions with negative $A$. This replaces the larger reserve needed when interpolating in $s$.

## Three excursions on supported paths

The checker also verifies $U\le0.4+7t/8$ by line 32. It tests each parent line at both interval endpoints for two lower bounds, uniformly over flags.

| Rows | Number | Interval | Lower bound |
|---|---:|---:|---:|
| Incoming 3 and containing exits 0, 2, 3, 4 | 22,430 | $[0.13,0.15]$ | $0.1$ |
| Nonzero incoming and at least four exits | 166,913 | $[0.060,0.096]$ | $0.85t-0.024$ |

Follow only paths admitting infinite continuation, as holds almost surely under stationarity. At an exceptional source take the entire excursion below, resetting the terminal flag to zero. The [rational checks](scalar.py) count the interior independently with a variable entrance weight $r$. Every individual occupation is a ratio of affine functions of $r$, by splitting on the entrance bit. There are at most six occupation factors across the two routes. After clearing denominators, each claimed identity has degree at most eight, so agreement at ten distinct rational points suffices.

At $S_z$ and $S_t$ use the [two routes to the sole connection](../outside.md#classifying-the-high-end-of-the-source-potential), with $r$ the odds at the connection in its detached component. Write $w$ for the sum of strict-ancestor products to the connection.

| Class | Lengths | Source $p$ | $w$ |
|---|---|---|---|
| $S_z$ | 2, 4 | $4(1+r)/(30+21r)$ | $36(1+r)/[(30+21r)(26+17r)]\le3/65$ |
| $S_t$ | 3, 3 | $(2+r)/(15+10r)$ | $(1+r)/[(3+2r)(13+9r)]\le1/39$ |

The source messages lie in $[0.13,0.15]$ by the respective odds caps $7614/59071$ and $7614/118210$. The bound $0.65\max(3\cdot3/65,5/39)<0.1 Q^4$ therefore pays a factor 3 or 5 on the whole excursion. No intermediate vertex belongs to $S_z,S_t,T$. The only possible four-child intermediate vertex has three leaf children.

At $T$ use both paths to the unique shared site $x$ and then **one more step** to the exterior. Write $r\in[1/16,1]$ for the odds at $x$ after deleting the center and all four children. The source occupation is $p=(1+r)/(17+5r)$, giving $t\in[0.060,0.096]$. The sum of the two products through $x$, before summing over exterior choices, is
$$
L=\frac{3r}{(17+5r)(4+r)}.
$$
On either route the total exterior child message is $-\log r$. A retained unused arm is a leaf, whose vacancy factor cancels the factor two in the odds at $x$ on the early route. Hence the sum of exterior terminal heights per route is bounded by
$$
B(r)=\frac85+\frac7{16}\frac{1-r^2}{r},
$$
using line 32, at most four exterior choices, and $-\log r\le(1-r^2)/(2r)$.

Put $c=17/16$, $q_0=999/1000$. We claim $c^2 L B(r)<q_0^3[0.85(p+p^2/2)-0.024]\le Q^3 U$. To verify the strict inequality, multiply right minus left by $d^2(4+r)$ for $d=17+5r$. This gives
$$
P(r)=q_0^3(4+r)\left[\frac{17}{20}((1+r)d+(1+r)^2/2)-\frac3{125}d^2\right]
-3c^2d\left[\frac85 r+\frac7{16}(1-r^2)\right].
$$
Its cubic coefficient $a$ is positive. Subtract $a(r-h)^2(r+2h)$ for $h=13/32$. The remaining quadratic has positive leading coefficient and negative discriminant, checked exactly. Thus $P(r)>0$ for $r\ge0$.

The one-exit intermediate arm cannot be exceptional. Crucially, **$x$ cannot be in either $S$ class**. The step into $x$ turns, making its new $+Y$ the direction of the first arm from the source. Thus its $-Y$ neighbor is the other arm. This site is deleted or a leaf, whereas both $S$ classes require a nonleaf $-Y$ neighbor touching $Z-Y$. A second visit to $T$ at $x$ is covered by the second factor $c$. This allows the full rewards 3 and 5 in (1).

## From supported paths to pressure

For the unrestricted $E$ use only (2), iterated with the initial flag zero. For (1) use the excursions at the exceptional sources and (2) everywhere else. Stop the latter construction when fewer than four steps remain. Terminal resets ensure each ordinary penalty comes from a pair of ordinary steps. Its source lies outside all three exceptional classes, so the pair is in $E_*$. Additional occurrences of $E_*$ can be charged freely since $1/40<1$. Excursion rewards cover every exceptional visit before the terminal. At most three final steps, each with at most five choices and reward at most five, and the uniform upper and lower height bounds cost a fixed factor.

Consequently the sum over supported paths of length $n$ of
$$
\left(\prod_{k<n}p(x_k)\right)40^{-\#E_*}3^{\#S_z}5^{\#S_t}c^{\#T}
$$
is at most $C Q^n$, with pairs counted at the $n-1$ possible starts and visits at the $n$ strict ancestors. A single finite physical approximant on the necessary prefix supplies compatible walk rows if the state omits them. Actual occupation messages satisfy the same local recursion by continuity. No label choice remains in the estimate.

Given the starting state, the conditional mean kernel gives a path law whose entropy is the sum of expected step entropies. It preserves the stationary marginal, and concavity gives mean step entropy at least $\mathbb E H(a)$. Apply log-sum to the displayed weights and this path law, then integrate over initial states. Each one-step term has multiplicity $n$ and the pair term multiplicity $n-1$. Divide by $n$ and let $n$ grow to obtain (1). The same argument with $E$ and no rewards proves the first inequality.

## Replay

From the repository root use GNU C++17, OpenMP, Bash, Python 3.11 or later and GNU core utilities.

~~~sh
bash consistency/reversals/turns/audit/replay.sh
~~~

The default command regenerates the walk and numerical proposal using the existing upstream generators. With the two untrusted inputs already available, the independent check alone needs about 1.2 GiB of memory. The [recorded run](verified.log) used the latter route. To export the verified intercepts in the same row-major, flag-major, 71 signed 32-bit integers per height format, set a new output path.

~~~sh
EXPORT_HEIGHTS=checked.bin bash consistency/reversals/turns/audit/replay.sh walk.txt proposal.bin
~~~

The full regeneration needs about 3 GiB of free memory and at least 600 MiB of temporary disk, plus 487 MiB for an optional export. The floating search is outside the proof. Different proposals must still pass the final integer sweep.

# An exact cutoff for a degree-based return bound

Use the [first-completion operators](README.md) at unit activity. We bound the sum through a specified horizon $m$, counting **all** first completions of lengths at most $m$ together. The weight after the completion can depend on the walk row there. This lets different rows transfer mass to each other.

**Result.** For $m=12,15$ respectively there exist positive row vectors $w$ with $0.01\le w_v\le2$ such that
$$
h(s)=\sqrt{p(s)w_{v(s)}},\qquad
R_{\le m}h(s)\le r h(s),\qquad r=0.910,\ 0.992
$$
respectively. The label $v(s)$ is the [memory-ten walk row](../audit/README.md). In particular $1/58\le h\le1$ since $1/33\le p\le1/2$.

At 16 edges the relaxation below admits a nonzero nonnegative vector amplified by a factor at least $1.03$ in **squared** units. It cannot certify contraction at that horizon or any larger one with a positive row vector. This is a limitation of the displayed majorant. It gives no expanding physical example. The [curvature estimate](curvature.md) passes 16 using the same walk rows.

## One vertex

Let $d$ be the actual number of children and $p_j$ their occupation probabilities. Put $\bar p=\sum p_j/d$ when $d>0$. The ordered odds product, arithmetic-geometric mean and Cauchy-Schwarz give, for $b_j\ge0$,
$$
\frac{(p\sum_j\sqrt{p_j b_j})^2}{p}
\le p\sum_j p_j\sum_j b_j
\le \frac{d\bar p(1-\bar p)^d}{1+(1-\bar p)^d}\sum_j b_j
\le A_d\sum_j b_j .
$$
The six $A_d$, starting at zero, are $(0,166667,211786,229981,240369,247088)/10^6$. For $t=1-\bar p\in[1/2,1]$ check the minimum of $A_d(1+t^d)-d(1-t)t^d$ at $t=\max(1/2,(d-A_d)/(d+1))$, by differentiation. Leaves have zero continuation. The [scalar check](scalar.py) also verifies all constants used for the middle range of gaps.

## The relaxed map

Fix a nonnegative terminal vector $w$ on all 359,225 rows. Let $B_0(v,f)=0$ for all rows and incoming flags. For $t=1,\ldots,m$, at row $v$ maximize over all nonempty subsets $Y$ of its legal symbols. The maximum over no choices is zero. Set $d=|Y|$ and let $v_j,f_j$ be the successor row and outgoing flag on $j$, using the [ordinary marking rule](../audit/README.md#flags-slopes-and-integer-comparisons). Set
$$
a_j=B_{t-1}(v_j,f_j),\qquad
b_j=\begin{cases}
\max(a_j,w_{v_j}) &\text{if this exit may complete a marked pair},\\
a_j &\text{otherwise},
\end{cases}
\qquad
B_t(v,f)=\max_Y A_d\sum_{j\in Y}b_j .
$$
An exit may complete the pair if its bit is in $f$, the current incoming symbol is nonzero, and $d\le3$ with the usual degree-three exceptions. Thus $f_j=0$ on a possible completion. We propagate the geometric flag even where a source would be exempt from a penalty. Neither $D\ge9$ nor six visible sites is required for permission to stop. Stopping and continuing may be selected separately on each eligible edge.

Every physical first completion is allowed by this rule. Apply the one-vertex bound inductively to the actual stopping tree, using terminal values $\sqrt{p_j w_{v_j}}$ at completed edges. Unfinished paths contribute zero at the horizon. This proves
$$
(R_{\le m}h(s))^2\le p(s) T_m(w)_{v(s)},\qquad T_m(w)_v=B_m(v,0).
$$
The map $T_m$ is monotone, positively homogeneous and nondecreasing in the horizon. The latter follows by monotonicity of the recursion from zero.

## Upper and lower certificates

Use integer units of $10^{-9}$ and round each division by $10^6$ after each level, upwards for an upper calculation and downwards for a lower one. Denote the resulting horizon maps by $T^+_m$ and $T^-_m$. Monotonicity sandwiches the exact map. Start every calculation at the all-ones vector.

* At 12 and 15, perform three passes $w\gets\max(0.01,T^+_m(w))$ componentwise. The fourth pass verifies $T^+_m(w)\le r^2 w$ without applying the floor. The largest ratios rounded up in millionths are respectively 825719 and 983085.
* At 16, take two passes $z\gets T^-_{16}(z)$ without a floor. The third pass verifies $T^-_{16}(z)\ge1.03 z$. The smallest ratio where $z$ is positive, rounded down in millionths, is 1036965. Zero coordinates also satisfy the inequality.

For any strictly positive vector $w$ choose the largest $c>0$ with $cz\le w$. A coordinate of equality has $z_v>0$. At that coordinate $T_m(w)_v\ge1.03w_v$ for every $m\ge16$, by the three properties of the map. This proves the cutoff claim.

## Two ways to calculate each maximum

The [verifier](verify.cpp) checks equality **before rounding**, at every row, flag, step and pass.

1. The first calculation enumerates all subsets, rotating directions to compute the outgoing flags. It takes the better of stopping and continuing on each eligible exit.
2. The second sorts the unmarked contributions. At each size it takes a prefix of this list, since the objective increases in every entry. If a selected set itself sends flags, its actual value is at least the unmarked value because $B_t(v,f)\ge B_t(v,0)$. Also try all available four-child sets with their prescribed outgoing flags, here computed from the hole, the step and the orientation bit. For stopping, try the best single contribution and the best two if available. Separately take the largest three after dropping the excluded symbol, when at least three are available. Missing directions contribute zero to the order statistics.

The arrays start at zero. The program bounds every output by $100\cdot10^9$ units before use. Each sum contains at most five terms and the integer multipliers are at most $10^6$. The signed 64-bit products, sums, ratios and exact comparisons all fit. The search for row weights only supplies candidates. The decisive tests compare the last pass with its input on every row.

## Replay

From the repository root use Python 3.11 or later, GNU C++17, OpenMP, Bash and GNU core utilities.

~~~sh
bash consistency/reversals/turns/returns/replay.sh
~~~

An optional single argument supplies an existing walk table with the pinned digest. The [recorded run](verified.log) includes the forward check of the walk and the two calculations above. The short-return bounds do not require the earlier height file. The long-tail and frequency arguments also use the [previous full five-site proof](../shell/full.md#replay).

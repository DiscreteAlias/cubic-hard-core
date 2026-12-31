# The same occupation on both sides of an edge

**Update.** The [finer calculation](audit/README.md) gives 0.9846 through 28 and 0.9963 through 29 with the second weight below.

At unit activity let $R_k$ be the [first-completion operator](../README.md#the-first-completion-operator) for $E_{9,6}$ with the specified ordering. The estimate below bounds the sum of **all** first returns through a given horizon, with the actual occupations multiplying the paths.

**Theorem.** There is a weight $h$ on physical recursion occurrences, determined by the walk row and the true occupation there, such that
$$
1/72\le h\le 1,\qquad R_{\le28}h\le0.9893h.
$$
A different weight gives $R_{\le17}h\le0.9238h$. Both have the same uniform bounds. Some intermediate estimates are listed here. Each row of the table uses a single weight.

| Mesh | 16 | 17 | 20 | 23 | 26 | 27 | 28 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16 | .9210 | .9238 | .9320 | .9539 | .9962 | | |
| 32 | .9462 | .9495 | .9589 | .9672 | .9761 | .9795 | .9893 |

In contrast, the [optimal local relaxation with a fixed square-root shape](../local.md) has a certified obstruction at 17 even with only [physically witnessed terminal labels](../audit/README.md). Here the function of occupation can change with the walk row, the flag and the remaining time. Passing a real occupation variable from the current calculation to its parent lets the two inequality tests use the same value. We still allow the earlier generous stopping choices. The results do not establish a cutoff at 28.

## The upper functions

Write $t=-\log(1-p)$ for a vertex and $s=\sum_i t_i$ over its children. Then
$$
p=P(s)=(1+e^s)^{-1},\qquad t=T(s)=\log(1+e^{-s}),\qquad 0\le s\le5\log 2<7/2.
$$
A vector $D$ represents the function $\min_k(D_k+kt)$, for integers $0\le k<K$. All intercepts are nonnegative. The terminal weight is represented by $W_v$ on each walk row $v$. We divide the entire terminal function by its global cap at the end, which preserves the comparison by linearity.

At horizon zero use the zero vector for every continuation. For each additional step use the following two groups of possible children at a row.

* **Continue.** Try all nonempty subsets of the [legal symbols](../../audit/README.md). For each child use the previous horizon on its successor row with the prescribed outgoing flag.
* **Possible stop.** At nonzero incoming symbol try the subsets of size at most three with the [degree-three exceptions](../degree.md#the-relaxed-map). At each exit marked by the incoming flag, replace each child intercept by its maximum with the terminal intercept there. The outgoing flag on all these exits is zero.

In each group and at each common slope $j$, take the largest sum of the child intercepts. Write the resulting numbers as $A_j$. For every allowed choice in that group the parent sum including the factor $p$ is bounded above by $P(s)(A_j+js)$ for **each** $j$. This uses the actual $t_i$ in all the child inequalities. A possible stop can use either the continuing or the terminal function. Maximizing their intercepts before taking the minimum over slopes gives an upper bound. The freedom to continue includes cases where the shell thresholds would prohibit a stop. No independence between physical exits is assumed.

Transform each group by the next rule to upper lines in $t$, and take the componentwise maximum of the two output vectors. A leaf contributes zero. This proves the upper bound by induction on the horizon. Only flag zero is used at the start. The other needed flags are exactly among those sent by four-arm subsets.

## Tangent test over the entire continuum

For parent slope $k$ and nonnegative intercept $d$, it is sufficient to prove
$$
A_j+js\ \le\ d(1+e^s)+k(1+e^s)T(s).
$$
Both functions multiplying $d,k$ are convex. For the second, the first derivative is $e^sT(s)-1$ and the second is $e^s(T(s)-P(s))\ge0$. Take a cell of width $1/M$ and midpoint $c$. Pick any one child slope $j$ for this cell. Use the tangent at $c$ on the right. With $z=s-c$ we need only the two endpoint tests
$$
d\ \ge\ (A_j+js)P^\# - k T^\#,\qquad
P^\#=\frac{1}{1+(1+z)e^c},\qquad
T^\#=T(c)-zP^\# .
$$
Indeed, multiplying through by $1/P^\#$ gives an affine inequality in $s$. The choice of $j$ by a decreasing scan at successive midpoints is a heuristic. Its optimality is unnecessary.

The [grid generator](grid.py) encloses $e^c$ by the sum through order 60 and an upper tail beginning with term 61 and ratio $c/62$. For a lower bound on $T(c)$ it sums 79 positive terms of $-\log(1-P(c))$ with downward fixed-point rounding. It rounds $P^\#$ up in units of $2^{-30}$ and $T^\#$ down in units of $1/B$, using the correct side of the bound on $P^\#$ for each sign of $z$. All inputs $A_j+js$ are nonnegative. The [verifier](certify.cpp) rounds the positive product upwards, subtracts the slope term and takes the maximum with zero over all endpoints. This covers the full interval without a floating-point interpolation assumption.

## Finding and checking the weights

| $M$ | $K$ | $B$ | Cap | Floor | Fit horizon | Last verified horizon |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 32 | $2^{24}$ | 9 | $1/8$ | 23 | 26 |
| 32 | 64 | $2^{22}$ | 18 | $1/4$ | 28 | 28 |

Start with the cap for every terminal intercept. For three passes compute the horizon vectors from scratch, take the flag-zero outputs and rescale their peak horizontal intercept to the cap. For a scale factor $a$, obtain an intercept at $k$ by interpolating the original lines at $k/a$ and multiplying by $a$. Above the largest available slope reuse the last intercept, since $t\ge0$. Round up and apply the floor. The resulting weights are proposals only.

In the fourth pass the code checks all proposed terminal intercepts against the floor and cap. At each row on each level it checks the group maxima both by enumerating all subsets with rotated direction masks and by taking order statistics and the four-arm choices. In the second method the full unmarked sum covers all unmarked choices by nonnegativity. If that full set sends flags, the actual flagged contributions dominate the unmarked ones. The stopping group takes the largest three outside the excluded symbol, or that symbol and one other, padding by zeros. The two computations use the same tangent transformation.

For the test at factor $r<1$, let $C$ be the final flag-zero output. At every row and every integer slope $k$ check
$$
(1-\theta)C_i+\theta C_{i+1}\le r W_k,\qquad i=\lfloor rk\rfloor,\quad \theta=rk-i.
$$
The corresponding mixture of upper lines has slope $rk$, so taking the minimum over $k$ proves the desired bound with the **whole terminal function**. Testing the horizontal intercept alone would be insufficient.

All intercepts are stored in units $1/B$. The program verifies after each level that the needed arrays are decreasing in the weak sense, nonnegative and below $20B$ or $46B$ respectively. The five-term sums and midpoint increments fit signed 32 bits. For the positive product use signed 64 bits. Even $(5\cdot20+31\cdot3.5)2^{24}\cdot0.51\cdot2^{30}$ and $(5\cdot46+63\cdot3.5)2^{22}\cdot0.51\cdot2^{30}$ are below $2\cdot10^{18}$, with the rounded quotients below $2^{31}$. The scaling products and the comparisons at denominator 10,000 also fit signed 64 bits.

## Necessary gaps in a zero-score law

Use the [restriction to endpoints with two more steps](../continuation/README.md). In that proof replace $58$ by $72$ and $C$ by 660,000. The tail beyond 40,000 is less than $43/10^8$ in the corresponding weighted norm. The [gap check](gaps.py) verifies the rational implications of the short bounds, assuming the earlier five-site test and the endpoint floor. The following fractions of all completions would be required at zero score.

| Gap to the next completion | Required fraction |
|---|---:|
| 17 to 40,000 | $>1/243$ |
| 18 to 40,000 | $>1/253$ |
| 21 to 40,000 | $>1/286$ |
| 24 to 40,000 | $>1/438$ |
| 27 to 40,000 | $>1/882$ |
| 28 to 40,000 | $>1/1035$ |
| 29 to 40,000 | $>1/2055$ |

These are nested conditions. For the second weight a sufficient remaining estimate on retained endpoints is $L_{[29,40000]}h\le0.0106h$, where $L$ is the restricted operator. Indeed $0.9893+0.0106+43/10^8<1$. The criterion also allows a change of weight and a joint calculation over all lengths.

## Replay

Use the [same walk](../degree.md#replay), Python 3.11 or later, GNU C++17 with OpenMP, Bash and GNU core utilities. Allow 2 GiB of memory. From the repository root run

~~~sh
bash consistency/reversals/turns/returns/coupled/replay.sh walk.txt
python3 -IB consistency/reversals/turns/returns/coupled/gaps.py
python3 -IB consistency/reversals/turns/returns/coupled/tangent.py consistency/reversals/turns/returns/coupled
~~~

Use `MESH=16` or `MESH=32` to run just one calculation. The [first log](mesh16.log), [second log](mesh32.log) and [gap check](gaps.log) record the comparisons. Slack is measured in units $1/(10000B)$ before normalizing the terminal weight. A calculation using the second proposal failed the sufficient test at 29 with an upper factor of 1.0024. It supplies no lower bound at 29.

The [independent scalar check](tangent.py) uses an alternating exponential sum and an inverse hyperbolic tangent series. It [reproduces](tangent.log) all 336 directed endpoint pairs and checks 1,184 scaled slopes. It does not repeat the horizon sweep.

The [independent integer sweep](audit/README.md) reconstructs all 13 margin minima for the second weight. At 29 steps the same sufficient test already has a negative margin at factor one.

# A smaller tail after clipping the terminal weight

At activity one use the [first completions](../README.md) of $E_{9,6}$. Keep endpoints with at least one two-edge continuation as in the [restricted operator](../continuation/README.md), denoted by $L_k$. Let $h$ be the [mesh-32 terminal weight](../coupled/README.md) **before division by 18**, and $U$ the [five-site height](../../shell/full.md) at flag zero. Set
$$
h_* = \min(h,54.6 U),\qquad q=99929867/10^8 .
$$
The same weight satisfies
$$
L_{\le29}h_*\le 0.9963h_*,
\qquad
\sum_{k\ge2} q^{-k}L_kh_*\le100h_* .
$$
It inherits each rate $r\ge0.946$ established for $R_{\le m}h\le rh$, including the [refined calculation through 29](../coupled/audit/README.md). In particular
$$
L_{>20000}h_*\le 100q^{20001}h_*<0.000081h_* .
$$
Thus $L_{[30,20000]}h_*\le0.0036h_*$ would suffice for strong spatial mixing. We have no estimate this small for that interval.

## Transferring a short estimate

Suppose $R_{\le m}h\le rh$ with $0.946\le r<1$. Write $F=R_{\le m}h/r$, so $F\le h$. We show $F\le54.6U$ whenever the start has a two-edge continuation. Else $F=0$. By positivity this proves $R_{\le m}h_*\le r h_*$.

Write $t=-\log(1-p)$ at the current occurrence and $t_j$ at an actual child. For walk row $i$ use $j$ to index all legal exits, and use the same letter for the successor row in sums over its neighbors. Let $D_{j,v}$ be the mesh-32 intercept at slope $v$ in real units, so $h_j\le D_{j,v}+vt_j$ and $h_j\le18$. Put $b=5814540/2^{23}>\log 2$. The odds equation gives
$$
p\sum_{j\ {\rm actual}} t_j= -p\log p-(1-p)\log(1-p)-t\le b-t .
$$
For each $v=58,\ldots,63$,
$$
F\le \frac12\sum_{j}D_{j,v}+v(b-t). \tag{1}
$$
Indeed, after the first edge an arm without a possible completion on its exits contributes at most $R_{\le m-1}h(j)/r\le h_j$ before multiplication by $p$. A possible completion uses an arm with at most three exits. On that arm, stops have value $h_x$ at an exit $x$, and continuations have value at most $rh_x$ because the arm cannot itself start an event. The arm contributes at most
$$
\frac{p_j}{r}\sum_{x\ {\rm exit}} h_x\le (54/0.946)t_j\le58t_j .
$$
This proves (1) using $p\le1/2$ and nonnegative intercepts. If a completion in the first two steps is impossible, all integer slopes $1\le v\le63$ work.

Let $d$ be the number of legal exits from the current row, $a$ the largest legal exit count of any successor and $z=2^a/(1+2^a)$. A start with a two-edge continuation has $a\ge1$ and satisfies
$$
\log(1+33/(65\cdot 2^{d-1}))\le t\le\log(1+z).
$$
For the lower bound at least one child is a nonleaf and has vacancy at least $33/65$. For the upper bound every actual child has vacancy at most $z$. A possible completion in two steps requires nonzero incoming symbol, $d\ge4$ and
$$
t\le \log(1+z^3\min(z,8/9))
$$
because there are four actual children and at least one has at most three exits. This allows the smaller slopes above the last threshold.

## Small values of the occupation

A second use of (1) controls the low end. For a bound $s_0\le\sum_{j\ {\rm actual}}t_j$, put
$$
F\le \frac{t}{r_0}\left[\frac12\sum_j\sum_{k\ {\rm exit\ of}\ j}D_{k,63}+63(db-s_0)\right]. \tag{2}
$$
Here $r_0=0.946$ always works, and $r_0=1$ works if a completion in two steps is impossible. To prove (2), an arm without a possible completion contributes at most $F(j)$ before multiplication by $p$. Use (1) at that child. For an arm that might complete, apply $h_k\le D_{k,63}+63t_k$ directly to its exits. After multiplying by $p_j/r$ the result is bounded by the right side of (1) at $j$ divided by $r$. Sum these nonnegative bounds and use $p\le t$. For $d=5$ and $t\le0.060$ the actual child count must be five, since four or fewer would give $t\ge\log(17/16)$. Thus the stronger choice $r_0=1$ applies throughout this range.

## Exact comparisons

The [checker](compare.cpp) tests all 359,219 rows allowing two more steps. The lower endpoint uses $\log(1+x)\ge x-x^2/2$ rounded down in units of $10^{-8}$. Both upper thresholds round up in those units. For (2) the cut endpoints in thousandths are $35,40,45,50,55,60$ at $d=5$ and $70,80$ at $d=4$. At each right endpoint $T$ the [scalar checks](scalars.py) verify $(e^T-1)e^{s_0}<1$ for the chosen lower bound on the sum. On each such interval (2) is linear and $U$ is concave, so the endpoints suffice.

Elsewhere use the minimum of $h$ and the available lines (1). For each envelope insert lines from largest slope to smallest. Remove the last line while the new crossing is at or before its starting point. This leaves increasing starting points for the minimizing lines. The program walks the union of the two lists of crossings, testing both ends of every interval where the numerator and denominator are affine. A dummy intercept 100 for excluded negative slopes cannot lower the envelope on $0\le t\le b$ since $100-63b>18$.

| Ratio bounded | Upper bound in millionths | Maximizing row |
|---|---:|---:|
| $U/h$ on the full interval | 45,782 | 273117 |
| (2) divided by $U$ | 45,952,488 | 340042 |
| Remaining upper envelope divided by $U$ | 54,561,973 | 253715 |

All crossings use integer differences and positive denominators. Both coordinates are bounded in magnitude by $7\cdot10^9$. The intercepts in the comparison are at most $10^9$ in absolute integer units. The slope-63 grandchild sum is at most $25(3/2)2^{22}$. Products including the millionfold scale are below $2^{127}$ and use signed 128-bit arithmetic.

Consequently $F\le54.6 U$ and $U/h_*\le\max(0.045782,1/54.6)=0.045782$ on starts with a continuation. The [prefix bound](../README.md#what-the-factor-40-buys) yields the claimed all-length estimate since $40\cdot54.6\cdot0.045782<100$. The weights remain bounded above and away from zero by the global bounds on $h,U$.

## Required gaps at zero score

For a stationary physical law of score zero the following fractions of completions must have their **next** completion in the indicated range.

| Gap in edges | Required fraction |
|---|---:|
| 17 to 20,000 | $>1/198$ |
| 18 to 20,000 | $>1/213$ |
| 21 to 20,000 | $>1/268$ |
| 24 to 20,000 | $>1/344$ |
| 27 to 20,000 | $>1/488$ |
| 28 to 20,000 | $>1/578$ |
| 29 to 20,000 | $>1/791$ |
| 30 to 20,000 | $>1/3726$ |

For a short cutoff $m$, divide the contribution on gaps $m+1$ through 20,000 by $B>1$. The two remaining ranges share a single budget. The tilted operator on $h_*$ has factor at most
$$
r+100\max\{q^{m+1}/B,q^{20001}\}\le\rho .
$$
The [rational tests](scalars.py) check this and $B\rho^a<1$ for each listed denominator $a$ and the intervening cutoffs. The [stationary entropy argument](../continuation/README.md#gap-frequencies) therefore gives a fraction greater than $1/a$. The per-step frequency is greater than $1/(5258a)$.

## A separate volume bound for the untrimmed powers

The [polynomial estimate](../reference/README.md#a-polynomial-bound-for-the-true-returns) also admits a small improvement independent of clipping. For $m\ge1$,
$$
\sum_{j=0}^m R^j\mathbf1(s)\le 1.6\cdot10^{12}m^3,
\qquad
\sum_{j=0}^m R^jp(s)\le 9.7\cdot10^{10}m^3 p(s).
$$
For $x\ne s$ the normalized absolute covariance equals
$$
p(s)\left|\Pr(X_x=1\mid X_s=1)-\Pr(X_x=1\mid X_s=0)\right|\le p(s)/2 .
$$
Each conditioned occupation is either zero or an ordinary occupation in a smaller region, at most $1/2$. The [derivative identity](../../../../physical/response.md#a-derivative-with-no-cancellation) therefore bounds all paths ending at $x$ with terminal factor $p$ by $p(s)/2$. Without that factor the bound is $33/4$. At $x=s$ only the empty path contributes.

Paths through $n=5258m$ steps end in a lattice ball with $1+2n+2n(n+1)(2n+1)/3$ sites, by summing $4k^2+2$ on shells $k\ge1$. For longer paths, $40q^{5258}<1$ in the original prefix bound gives at most $0.65/(3\cdot10^{-6})$ per power for plain weights. For the ratio with endpoint factor divided by $p(s)$ multiply this by at most $33/2$. The [scalar check](scalars.py) verifies both totals. Neither gives a factor strictly below one.

## Replay

Use the canonical [walk](../degree.md#replay), [five-site table](../../shell/full.md#replay) and raw terminal proposal from the [independent sweep](../coupled/audit/README.md). Set `EXPORT_PROPOSAL` to an absolute output path when running that sweep. With Bash, Python 3.11 or later and GNU C++17 on a little-endian machine, run from this directory.

~~~sh
bash replay.sh walk.txt five.bin proposal.bin
~~~

The script checks all three digests. It tests the transfer and the numerical implications of the rates, taking the earlier short-return and five-site certificates as inputs.

See the [recorded replay](verified.log).

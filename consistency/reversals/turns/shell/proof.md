# Two-step bounds with the actual five-site contacts

Use the [same walk, flags and potentials](../paths/README.md#two-estimates-for-the-same-heights) at unit activity. Let $B=10^8$. The [ordinary and eight-path sweeps](../paths/review/sweep.md) and the [sharper interpolation](../paths/review/README.md) must pass on the **same intercepts** used below. They give a positive lower bound, $U\le0.65$, the ordinary marked rate $Q'=99929867/B$ and the two-edge rate $\rho=997/1000$ at $D\le8$.

The additional test has the form
$$
p_v\sum_j p_j\sum_{y\in N_j}w_{jy}U_{jy,0}(t_{jy})\le R U_{v,f}(t_v) \tag{1}
$$
for every incoming flag $f$. Here $j$ ranges over the four arms and $N_j$ contains its actual exits. The signed test uses the [weights](entropy.md#a-weighted-sum-over-paths) of the 34 exception geometries, with $R=974/1000$. The test of (1) itself needs only ordinary occupations. The signed hypotheses enter when turning the weights into an entropy cost.

## Encoding the joint restrictions

The [catalog](contacts.py) uses the [21 maximal masks](../geometry/README.md#checking-the-history-and-the-extensions). For a fixed incoming turn and missing symbol it takes every subset with exactly five visible sites and at least nine paths, deduplicating across maximal masks. Every compatible finite history of length at least five is covered. For each arm it reconstructs the step symbols at the child with the prescribed frame update. Earlier siblings cannot delete any of the five sites, by parity. Thus these are exactly the exits of that arm.

| Class | Description | Count | First source grid index |
|---|---|---:|---:|
| 0 | One-exit turn to a shared site, exceptional | 34 | 195 |
| 1 | Other one-exit turns to a shared site | 332 | 195 |
| 2 | Remaining nine-path cases | 316 | 183 |
| 3 | Ten paths | 16 | 162 |
| 4 | Weighted test on class 0 | 34 again | 195 |

The one-exit turn in the first two rows is unique by the [five-site argument](../signed/five.md#why-the-geometry-simplifies). For each walk row use every case with matching incoming symbol whose four arms and specified second steps are allowed. This may include extra cases from incompatible histories, which is safe for an upper bound. The signed replay checks class 4. The [unrestricted exception replay](exceptions.md) checks classes 0 and 4. The [full five-site replay](full.md) checks all five classes. Classes 0 through 3 use unit weights with no divided terminal.

For each case compute the five [prefix sums](entropy.md#one-exterior-for-all-prefixes) $Z_j^*$ for the exterior leaving all sites unblocked. A different exterior pins a subset of the positive shell sites vacant. By [conditional staggered association](../../../joint/flow.md#compactness-of-local-responses) this can only reduce $p_v$ and increase each negative-arm occupation $p_j$ in its own prefix. These bounds hold for every mixture, even though the mixing weights change with the prefix. In particular
$$
s=\sum_j t_j=\log((1-p_v)/p_v)\ge \log(Z_0^*/Z_4^*),\qquad
u_j=\sum_y t_{jy}=\log((1-p_j)/p_j)
\le\log\frac{Z_{j+1}^*}{Z_j^*-Z_{j+1}^*}.
$$
Here the arm positions in the prefix sums are zero-based. The catalog checks the lower grid index for $s$ in the table and calculates a separate upper index for each $u_j$ with rational bounds on the exponential. The opposite ends follow from $0.030768\le t\le0.693148$, giving indices $6|N_j|$ and 555 for the arm lower and source upper bounds, respectively. Grid spacing is $1/200$.

## Bounding the terminal sum

The [checker](check.cpp) uses $P(s)=1/(1+e^s)$ and $T(s)=\log(1+e^{-s})$. It uses a multiplier $r_j$ common to all terminals on an arm, with one exception treated before multiplication. For the weighted test the multipliers on $i,m,k,n$ are $2/7,3/2,1/64,1$. On arm $m$ divide the potential at $u$ by 96 before multiplying, for net weight $1/64$.

At each slope $b=(k-18)/16$ sum the actual intercepts of the flag-zero successors. For the divided potential an upper intercept is
$$
0.65/96-\min_{0.030768\le t\le0.693148} b t.
$$
Round upwards. Consequently any one of these lines $A(u)$ bounds the sum on an arm before multiplication by $r_j$. Pick one line per cell as in the [ordinary verifier](../audit/README.md#flags-slopes-and-integer-comparisons). At each node use the largest of zero and the incident lines.

For each $\alpha=(h-37)/16$, $0\le h<50$, take an upper bound on
$$
r_j P(u)[A(u)]_++\alpha T(u)
$$
over the arm interval. On an affine piece the second derivative is at least $-(2r_j\cdot 3.25+37/16)/4$ since $P\le1/2$ and $P''\ge0$. The kink of the positive part has an upward derivative jump. The excess above the chord is at most this curvature bound in magnitude times $(1/200)^2/8$. Use 750 grid units for $r_j\le1$ and 960 for $r_j=3/2$. Round products up. The search for the maximum at mesh nodes uses decreasing lower bounds on $T$, followed by the sign correction $\max(h-37,0)$ in sixteenths of a unit. The earliest maximizing node moves weakly left with increasing $h$, justifying the two recursive ranges in `Compare`.

For a fixed class and row, sum the four arm bounds at the same $\alpha$ and maximize over cases. Call the result $C_h$. Then $W_h(s)=C_h-\alpha s$ bounds the sum before the factor $p_v$ in (1). Pick an upper line at the cell midpoint and again use both incident choices and zero at each node. For every parent line $D+bT(s)$,
$$
P(s)[W_h(s)]_+-\rho(D+bT(s))
$$
has second derivative bounded below by $-(2\cdot37/16+3.25)/4$ away from upward derivative jumps. The reserve is 700 grid units. All three reserves are verified in [scalar.py](scalar.py).

The parent comparison minimizes the intercept across flags separately for every slope. In grid units it rounds up $P[W]_+$, adds the reserve, multiplies by $Q/\rho$ with $Q=9993/10000$, rounds up again, and compares with $Q$ times every parent line. The recursive node search for the worst gap is the one in [certify.cpp](../audit/certify.cpp). The reported gap is in units of $1/(16\cdot999300\cdot B)$ **after dividing by $Q$**. Thus a nonpositive gap proves (1) with $R=\rho$. In class 4 require a gap at most $-16\cdot999300\cdot1560000$ in those units. After interpolation this gives a right side at most
$$
\rho(U_{v,f}-0.0156)\le0.974 U_{v,f}
$$
since $U_{v,f}\le0.65$.

All input intercepts have magnitude at most $2B$ in grid units. The divided-line intercept has magnitude below $B$. Even five-term sums and the midpoint increment in `dominate` fit signed 32-bit integers. The checker bounds the clipped arm and parent mesh values by $23B$ and $30B$ before multiplication. The largest product with the arm multiplier numerator is at most $69B^2$. With the sign adjustments, rounding and rate conversions the intermediates fit signed 64-bit integers. The minimum integer used for an empty class is never used in an arithmetic operation.

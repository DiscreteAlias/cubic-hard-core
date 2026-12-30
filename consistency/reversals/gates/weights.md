# A uniform weight for the gate calculation

For the [one-gate estimate](README.md) use the [ordered walk compiler](../../../mixing/README.md#which-branches-are-impossible) at memory ten with extra words, quotienting by equal child multisets. All subsets of a row are allowed. Use each occurrence separately, even when several lead to the same class. There are 359,222 classes. The quotient preserves the property of having five legal children all of which have five legal children.

Write $s=\sum_j t_j$ over the actual children, $t_j=-\log(1-p_j)$. At activity one,

$$
t=t(s)=\log(1+e^{-s}),\quad p=p(s)=\frac1{1+e^s},\quad 0\le s\le 5\log 2<3.47.
$$

For a class $i$ use
$$
H_i(t)=\min_{0\le k<48}(D_{ik}+b_k t),\qquad b_k=0.095(k-13).
$$

With $Q=1.01$ the following all hold.

* $QH_i(t)\ge p\sum_j H_{i_j}(t_j)$ for the actual children.
* $QH_i(t)\ge0.000008$ on the whole stated range of $s$.
* $H_i(t)\le\min(0.66,2.85t)$.
* On every full two-level row, $H_i(t)\ge0.20$ throughout $0.596\le t\le0.616$.

The last two statements follow by checking intercepts at slopes zero and 2.85, and both endpoints for every parent line on full rows, respectively.

## Bounding every omission

For fixed slope $b_k$, the sum of child weights is at most $A_k+b_k s$ for a full row or $B_k+b_k s$ for a proper subset of a nonempty row, where

$$
A_k=\sum_j D_{i_j k},\qquad
B_k=\sum_j\max(0,D_{i_j k})-\min_j\max(0,D_{i_j k}).
$$

Indeed, a proper subset omits at least one occurrence. A row with no legal children uses zero. Split $[0,3.47]$ into 694 equal cells. On each choose one slope for each case, holding it fixed on that entire cell. The slopes may differ between cases. Their selection need not be optimal.

At each endpoint, take the maximum of zero and the two chosen bounds from each adjoining cell. Call the result $w$. The [integer test](check.cpp) requires
$$
Q H_i(t(s))\ge p(s) w+0.000008.
$$

These inequalities imply positivity with the same reserve throughout by concavity of $H_i$ in $t$ and monotonicity of $t(s)$. To check interpolation, fix a chosen child line $D+bs$ and any parent line $D'+b't$. On the subinterval where $D+bs\ge0$ put
$$
f(s)=p(s)(D+bs)-Q(D'+b't(s)).
$$
A subinterval endpoint either has the grid guarantee or has $D+bs=0$ and the positivity guarantee. Both give $f\le-0.000008$. On this subinterval
$$
f''=p(1-p)\big((1-2p)(D+bs)-2b-Qb'\big)\ge-2.431 .
$$
Here $p\le1/2$ and both slopes are at most 3.23. The maximum excess over the chord is at most $2.431(0.005)^2/8<0.000008$. Where the child line is negative the comparison holds by positivity. This proves the required inequality for every parent line and every subset.

## Integer details

[grid.py](grid.py) constructs $p$ rounded up and $t$ rounded down at scale $10^8$, allowing fewer than two units of error in $t$. The exponential at $s\le3.47$ is enclosed by the degree-36 positive sum with twice the next term as an upper tail. For $t$ use $2\operatorname{atanh}(1/(1+2e^s))$. The argument is at most $1/3$, so after the term in degree 31 the remaining tail is at most three times its 33rd power.

Intercepts are integers in units of $10^{-8}$, with absolute value at most two before scaling. Products $b_k s$ at grid points are exact at this scale. The checker rounds $pw$ upward and adds 800 units. For the parent it takes the minimum of the 48 lines at the lower grid estimate for $t$, using the lower convex hull of the pairs $(k,D_{ik})$. Successive queries have decreasing $t$, hence a minimizing index can only increase. Subtracting eight units after truncating toward zero covers both integer division and the error below $2\cdot3.23$ units. It compares the two sides after clearing the rational multiplier $10100/10000$.

The scaled sum bound is at most $(10+3.23\cdot3.475)10^8$, including the unused final lookahead. The product with the scaled upper probability is below $2.2\cdot10^{17}$. Line evaluations, hull differences and cleared comparisons fit in signed 64 bits as well. The final sweep verifies the intercept range and checks all 249,300,068 cells, including the 10,539 full two-level rows.

## Replay

Run `bash consistency/reversals/gates/replay.sh` from the repository root. Use Python 3.11 or later, Bash, GNU core utilities, GNU C++17 with OpenMP, about 1 GiB of available RAM and 300 MiB of temporary disk. The script checks the walk source and generated graph hashes. The [proposal](propose.cpp) iterates upper hulls on successively finer samples. The checker can increase intercepts in unsuccessful rows before a fresh, read-only pass. Only the final integer tests matter. The script also runs the independent core counts and rational tilt tests. The large table is regenerated locally. The [saved run](verified.log) also includes the separate crossing check.

## A constraint on branching everywhere

This weight also gives an additional test for the [stationary problem](../../physical/stationary.md). Retain the memory-ten labels on a stationary lift, which exists by the [compact lifting argument](../../joint/README.md#carrying-the-common-exterior) with the finite labels included in the closure. Let $a$ be the actual step distribution and define
$$
\widehat a_j=\frac{H_{i_j}(t_j)}{\sum_k H_{i_k}(t_k)},\qquad
R=\frac{p\sum_k H_{i_k}(t_k)}{QH_i(t)} .
$$

At zero score there is an exact identity, with both terms on the left nonnegative,
$$
\mathbb E[-\log R]+\mathbb E D_{\rm KL}(a\|\widehat a)=\log(1.01).
$$
Expand the relative entropy. The sum before averaging is $\log Q-H(a)-\log p+\log H_i-\sum_j a_j\log H_{i_j}$. Stationarity cancels the last two terms. This argument also applies when the actions come from signed transport.

In particular $\mathbb E\|a-\widehat a\|_{\rm TV}<0.07054$. Indeed, group exits according to the sign of $a_j-\widehat a_j$. The log-sum inequality bounds the relative entropy below by that of the resulting binary laws. As a function of the first binary parameter this has minimum zero at the second parameter and second derivative at least four. Thus $D_{\rm KL}\ge 2\|a-\widehat a\|_{\rm TV}^2$, with the boundary cases by continuity. Apply Jensen and $\log(1.01)<0.009951<2(0.07054)^2$. This is an average restriction, allowing some individual rows to be far from the prediction.

# A stronger fourth-shell comparison for mixed deletions

Use the notation of the [fourth-shell calculation](README.md) and the [profile reduction](screen.md). The first two shells are full. Write $M$ for the omitted sites in $S_3$, $D$ for those in $S_4$, $m$ for the three counts of $M$ by shape and $J=S_3\setminus M$. Let $h_j=|D\cap K_j|$, $d_j=|K_j|$ and $B_j=\sum_{k\in D\cap K_j}b_{jk}$ with the pair multipliers from the fourth-shell calculation. When $p_4(M,D)>0.397$ we prove

$$
p_4(M,\varnothing)-p_4(M,D)
\ \ge\ \sum_{j\in J} B_j\,c_{\mathrm{shape}(j)}(m).
$$

The three integers after $10^9q$ on each profile line of [anchor.txt](anchor.txt) are $10^9c_i(m)$ in shape order 300, 210, 111. The [generator](anchors.py) recomputes these via [tilt.py](tilt.py). The hypothesis on $p_4$ is necessary for a competitor, since $p_5(M,D)\ge p_3$ and $0.397-p_3<0.365326397$.

## Separate the adjacent sites

Use a tilt by $\exp(s\sum_{j\in J} z_j I_j)$, $0\le s\le1$, starting from the actual second-shell vacancy law $\nu$ with the sites of $M$ already removed, all of $S_4$ present, and the origin and first shell removed. Write $\nu_s$ for the tilted law. Use $z_j=B_j$ for $h_j\le1$. Otherwise take the corresponding entry divided by 10,000.

| Shape | $h_j=2$ | 3 | 4 | 5 |
|---|---:|---:|---:|---:|
| 300 | 734 | 1788 | 3611 | 6488 |
| 210 | 1216 | 3040 | 5916 | |
| 111 | 2265 | 5142 | | |

These weights satisfy $z_j\ge B_j$. For two or more omissions, the checker verifies

$$
\exp(z_j)\le (1+2^{h_j-d_j})/(1+R_{j,\max})
$$

using the upper bound on insertion odds in [counts.txt](counts.txt). Thus the original increasing-density comparison still works. The same upper bounds on untilted conditional vacancy probabilities remain valid with $M$ removed, by parity monotonicity.

For $T=T_A$ put $E=\{T\subseteq X\}$, $a=|T\cap F_j|$, $l=|F_j\setminus T|$, and

$$
\gamma_{jT}=\frac{2^{d_j}+1}{2^{d_j+l}+1},\quad
L_v=\sum_{j\in J:v\in F_j}z_j,\quad
U_v(x)=\frac{u_v e^x}{1-u_v+u_v e^x}.
$$

Here $u_v$ is the unconditional model's upper bound on vacancy conditional on the other second-shell sites. Under $\nu_s$ the corresponding bound is $U_v(sL_v)$, by comparison of conditional odds.

The derivative of $\log\nu_s(E)$ is the sum of $z_j[\nu_s(I_j=1\mid E)-\nu_s(I_j=1)]$. For $a=0$ the difference is nonnegative. For $a>0$ the first probability is $\nu_s(F_j\setminus T\subseteq X\mid E)$. Its lower bound $\gamma_{jT}$ follows by removing the tilt, then deleting all other third-shell sites. Both operations decrease vacancy on the even sites by positive association and parity monotonicity. In the resulting star, making all $l$ sites vacant gives an extra option of occupying $j$ with relative weight $2^{-d_j}$. Summing over the $2^l$ assignments gives the displayed ratio.

The second probability is at most the first times $\prod_{v\in T\cap F_j}U_v(sL_v)$, by association and successive conditioning. By the arithmetic-geometric mean inequality the difference is therefore at least

$$
\gamma_{jT}\sum_{v\in T\cap F_j} \frac{1-U_v(sL_v)^a}{a}.
$$

For $a\in\{1,2,3\}$ define $P_{va}(L)$ as a downward-rounded right-endpoint sum for the integral over $0\le s\le1$ of $(1-U_v(sL)^a)/a$, using 64 equal intervals. The summands decrease with $s$. The program rounds up $e^x$ by summing through degree 20 with an upward-rounded term recurrence at scale $10^{10}$ and bounding the tail by the last term times $x/(21-x)$. All arguments lie in $[0,4]$.

For a fixed $v\in T$ only four or five markers enter the sum. Put $a_j=|T\cap F_j|$. The local check proves

$$
\sum_{j\in J:v\in F_j} z_j\gamma_{jT}P_{v a_j}(L_v)
\ \ge\
\sum_{j\in J:v\in F_j} B_j\gamma_{jT}P_{v a_j}(0.29).
$$

Here the left side can be evaluated using the **upper** load obtained by replacing every single-deletion multiplier with the largest for that shape. It suffices to bound the integral at this upper load. A missing marker makes zero contribution, just as $h_j=0$ does. The code enumerates all choices of the $h_j$ at $v$, for every local pattern of $T$. If the upper load is at most 0.29 the comparison follows by monotonicity. At larger loads the coefficient difference for a single deletion is nonpositive, so using the largest multiplier on both sides is conservative. For $h_j\ge2$ the left multiplier is fixed and taking the largest possible $B_j$ on the right suffices. This avoids treating the maximum possible tilt as if it occurred at every incidence.

After integrating, using $e^x\ge1+x$ and multiplying by $p_4(M,\varnothing)p_4(M,D)\ge0.397p_4$, the required charge for marker $j$ is obtained by summing the following contribution over $v\in F_j$.

$$
0.397p_4\sum_{A:v\in T_A}\nu(T_A\subseteq X)\ \gamma_{jT_A} P_{v,|T_A\cap F_j|}(0.29).
$$

## Account for the missing markers

Let $W_A$ be the vacancy probability for $T_A$ with no third-shell omissions. For each marker $i$ let $g_{Ai}$ be $65/64$ times the probability that $i$ is vacant given $T_A$ vacant in that same graph. These ratios use the counts in [baseline.txt](baseline.txt) and [counts.txt](counts.txt). Deleting $i$ multiplies the current probability of the event by $(1+R_i)/(1+R_i^A)$, using unconditional odds and odds with the event imposed. The numerator is at least $65/64$ by the degree bound. The denominator is at most its value before any omissions by parity monotonicity. Hence $\nu(T_A\subseteq X)\ge W_A\prod_{i\in M}g_{Ai}$.

Fix $j,v$. The other eligible markers exclude $j$, which must still be present. Round each $g$ down in units of $10^{-13}$. For each shape, compare the sorted factors of the actual omitted markers to the smallest eligible factors of that shape, using the specified omission counts. Concatenate the lists by shape and call them $x$ and $y$ respectively. They satisfy $0<y\le x\le1$ componentwise. Consequently

$$
\prod_i x_i\ge\prod_i y_i\left(1+\sum_i(x_i-y_i)\right).
$$

Indeed each ratio $x_i/y_i$ is at least $1+x_i-y_i$. Multiply the preceding contribution for event $A$ by this bound using $W_A$ as the starting probability. Round down the prefactor $W_A\gamma_{jT_A}P_{v,a_j}(0.29)\prod_i y_i$ in units of $10^{-13}$. Now sum over $A$ **before** minimizing the linear term in the selected markers $i$. Each marker has a single resulting coefficient, so summing the specified number of cheapest coefficients per shape gives a lower bound for every placement. Signed permutations are transitive on pairs $(j,v)$ of given shapes with $v\in F_j$. If an entire shape is absent, its charge is unused.

The costs for fifth-shell changes use [anchor_counts.cpp](anchor_counts.cpp) and the [same two transfers](README.md) with a fixed third-shell omission set. [anchors.py](anchors.py) groups the fourth-shell test sites under the symmetries of that set, keeping every distinct relative placement. The counts in [anchor_counts.txt](anchor_counts.txt) give the occupied and total counts in the first line for each set, followed by the maximum relative loss $(b-a)/(1+b)$ for each orbit. The resulting upper bounds in [anchor.txt](anchor.txt) round up the product of this loss and the exact starting probability in units of $10^{-9}$. The [mixed comparison](mixed.md) explains how they are used.

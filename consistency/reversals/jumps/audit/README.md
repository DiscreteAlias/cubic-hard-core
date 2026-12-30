# Independent audit of direct jumps

All three [jump inequalities](../README.md) pass at activity one in the [physical model](../../../physical/stationary.md). The ordinary potential admits a stronger bound on the four-child sources alone. At zero score, the mean positive variation on the first event exceeds **$93769/405>231$ per step**. Existence of a zero-score law remains open.

Let $l$ denote the incoming symbol and $y$ the actual exits, with $d=|y|$. A source is low when $d=4$ and $l\ne0$. A destination is high when $d\le2$, when $d=4$ and $l=0$, or when $d=3$ unless $l=1$ with $0\in y$ or $l=3$ with $3\in y$. For each event $E$, the immediate transition from low to high must also obey the destination condition below.

| Event | Additional destination condition | $\beta$ | $Q$ | $\Pr(E)$ at zero score |
|---|---|---:|---:|---:|
| $J$ | None | $1/10$ | 0.996994 | $>1/765$ |
| $J_3$ | $d\le3$ | $1/100$ | 0.9984 | $>1/2876$ |
| $J_T$ | $d\le3$ and $l\ne0$ | $1/100$ | 0.9994 | $>1/7673$ |

These bounds hold simultaneously. The events are nested. In $J_T$ the step into the source and the step into the destination are turns, since symbol zero denotes straight motion.

## The physical potential

Condition on all occupations outside the center and its available neighbors. Write $F\subseteq y$ for the neighbors left free by this conditioning. The neighbors lie on the same sublattice. With the center vacant every subset of $F$ is permitted. There is one more configuration with the center occupied. They have equal weight. With the [ordinary coefficients](../../../feasibility/drift.txt) and zeros at missing labels, the conditional mean of the potential is

$$
\frac{c_{l,d,0}+\sum_{m\subseteq F}c_{l,d,m}\,2^{|F|-|m|}}{1+2^{|F|}} .
$$

[Exact counts](audit.py) give a maximum of $-1594073/9$ over 320 low cases and a minimum of zero over 639 high cases including leaves. The earlier $-145613$ bound also covered certain degree-five rows. Averaging and taking physical limits preserves both inequalities. On a stationary lift carrying the ordinary occupations, every $J$ crosses every level $-1594073/9<h\le0$. The expected positive variation on these edges exceeds $1594073/(9\cdot765)=93769/405$ at zero score. Stationarity and boundedness give the same lower bound for total negative variation.

## Checking the walk without relying on the compiler proof

The [exporter](raw.cpp) obtains a candidate transition table. For each raw state $i$, [the audit](audit.py) finds a shortest reaching word $w_i$ by breadth-first search from the empty state. For every allowed transition $i\xrightarrow{a}j$, the word $w_j$ is a suffix of $w_i a$. Thus every history reaching $i$ ends in $w_i$. Initialize with symbol zero below the graph root.

For every rejected step the script simulates $w_i a$ directly in the [moving frame](../../../../mixing/README.md#which-branches-are-impossible). The first symbol sets the order and the back site is absent. If the first symbol is 1, its step was last in every preceding order. All neighbors of the back site except the current vertex are then absent. At each new step add the old center and every earlier neighbor to the absent sites, translate and rotate. Every one of the 157,418 rejections encounters an absent site. This proves coverage even in regions with arbitrary holes.

The script maps all 119,123 nonempty raw labels onto 29,255 proposed rows. It checks the incoming symbol, the presence or absence of each symbol, and the target of every present symbol. There are 506,922 nonempty subsets of legal rows. For the certified high test $H'$ check the degree-three exceptions against the entire legal row and apply the destination restrictions. The script checks containment in the physical test on each subset. The low count is 37,514 and the three certified high counts are 415,011, 393,529 and 265,774.

## Checking the heights in the parent message

The previous row supplies a bit $f$ indicating that it was low. Write $g$ for the low indicator of the current subset. All selected children inherit $g$. For each row and bit take the proposed height
$U(t)=\min_{0\le k<36}(D_k+b_k t)$ with $b_k=(k-9)/8$, $|D_k|\le2$ and $D_k$ in units of $10^{-8}$. The ratio of occupied to vacant counts is the probability that all exits are vacant after deleting the center. Factoring these vacancies in order gives the product $\prod_j(1-p_j)$ for the true ordered child probabilities. Thus with $t=-\log(1-p)$,

$$
p(t)=1-e^{-t},\qquad
s(t)=-\log(e^t-1)=\sum_{j\in y} t_j,\qquad
0\le s\le5\log 2<3.47 .
$$

[The new verifier](verify.cpp) uses 3,313 cells in $0.03064271\le t\le0.69314719$ of width at most $1/5000$. This interval covers the stated $s$ range. Throughout it $p>1/34$ and $|s|\le3.5$. Each parent line is evaluated exactly at the endpoints. Positivity there implies positivity throughout, and the zero slope gives $U\le2$.

For each legal row, exact degree $d>0$ and slope $b_k$, sum the $d$ largest child intercepts at bit $g$, even when some are negative. Call that sum $A_k$. Every $A_k+b_k s$ bounds $\sum_{j\in y}U_{j,g}(t_j)$ for every subset of that size. A convex combination of two such lines also works. The certificate seeks a single line $A+B s$ of either form on each cell. For both bits and every parent line $D+bt$, put $\rho=\beta^{f\mathbf1_{H'}}$ and require at both endpoints

$$
F(t)=Q(D+bt)-\rho p(t)(A+B s(t))\ge 68\cdot10^{-8}.
$$

Since $s'=-1/p$ and $p'=1-p$,

$$
F''=\rho(1-p)(A+B s+B/p)
\le 10+3.25(3.5+34)<132 .
$$

The loss below the chord is at most $132/(8\cdot5000^2)=66\cdot10^{-8}$. This proves $\rho p\sum_{j\in y} U_{j,g}\le Q U_f$ throughout, including changes of minimizing parent slope.

### Endpoint arithmetic

Use $M=10^8$. For each endpoint the Python script verifies an upper bound $P/M$ on $p$ and bounds $s_-\le s\le s_+$ in units of $1/M$. It checks $P e^t\ge M(e^t-1)$ and
$e^{s_-}(e^t-1)\le1\le e^{s_+}(e^t-1)$ by rational bounds on exponentials. For $|x|\le4$ use the degree-31 Taylor sum with error at most $2|x|^{32}/32!$ since the subsequent ratios are at most $4/33$. Floating point only suggests the bounds.

For $q=10^6 Q$ and $B_f=8M U_f$, put $C_f=100qB_f-68\cdot8M$. The common allowance in units of $1/(8M^2)$ for $p(A+B s)$ is $\min(C_0,C_1/\rho_1)$ where $\rho_1$ denotes the factor at bit one. Subtract $P$ times $8M\max(0,A+B s_\pm)$, taking the adverse endpoint. The remainder is a lower bound on the available margin. For slopes $u,v$ with left and right margins $L_u\ge0>R_u$ and $R_v\ge0>L_v$, a common convex combination succeeds when $L_u R_v\ge L_v R_u$. Indeed the weight on $u$ may be any number from $-L_v/(L_u-L_v)$ to $R_v/(R_v-R_u)$. Because each line independently bounds the child sum, a shared combination works throughout the cell by the same second derivative bound. The first test used 42 such combinations. Neither restricted test needed one.

Each allowance is positive and bounded by $C_0\le1.6\cdot10^{17}$. The subtracted quantity is at most $8M^2(10+3.25\cdot3.5)=1.71\cdot10^{18}$. The scaled penalty multiplication and margin cross products use signed 128-bit integers, with products below $3\cdot10^{36}$. The remaining integer operations fit signed 64 bits. Each test covers 755,092,334 combinations of row, degree, bit and cell.

## Stationarity with randomized actions

Start the state in its stationary marginal, draw the action $a$ from its conditional law given the state at each step and then take the chosen exit. This preserves the one-edge law and keeps the original action entropy. Initialize $f=0$. If labels were omitted, choose compatible labels for the entire depth-$n$ prefix before sampling the path. A single finite physical approximant provides them, and the first compatible assignment in a fixed finite order is measurable. Conditional on each history and action, log-sum applied to the checked inequality gives

$$
H(a)+\log p+ f\mathbf1_{H'}\log\beta
+\sum_j a_j\log U_{j,g}-\log U_f\le\log Q .
$$

Leaves have zero stationary mass. On $n$ edges the $n$ processed rows count only a subset of the actual transitions in $E$. Replacing the count by the actual count decreases the left side because $\log\beta<0$. Sum in expectation and telescope the bounded log heights. Divide by $n$ and let $n$ grow to get
$\sigma+\Pr(E)\log\beta\le\log Q$ for $\sigma=\mathbb E[H(a)+\log p]$. The script verifies $Q^N<\beta\le Q^{N-1}$ by integer powers for the three displayed denominators $N$ and also for $Q=0.997$, $\beta=0.1$, $N=767$. At zero score, division by the negative number $\log\beta$ yields $\Pr(E)\ge\log Q/\log\beta>1/N$.

## Replay

From this directory run `bash replay.sh` or pass the repository root as the first argument. This requires GNU C++17 with OpenMP, Bash, GNU core utilities, sed and Python 3.11 or later. The script uses two threads and a temporary directory. The existing compiler and proposal/repair programs only supply candidate tables. This audit checks their output independently. The [recorded run](verified.log) includes the table hashes. Different proposals must pass the same inequalities.

# A tradeoff between occupation loss and missing squares

Consider the [stationary equality problem](../physical/stationary.md) below the first edge at activity one, using the prescribed orders on finite induced cubic regions. Let $d$ count present children and $\ell$ count intact squares as in the [joint tests](../joint/README.md). Put

$$
J=\mathbf1\{\ell<5+3\mathbf1_{d=5}\},\qquad
R=\mathbf1\{d\le3\},\qquad b=-\mathbb E\log p.
$$

Thus $J=0$ means either five children with eight squares or four children with five squares. At equality $b$ is the mean entropy of the step distribution, in natural units.

**Necessary conditions.** Every physical stationary equality law satisfies

$$
\mathbb E J>0.0058,\qquad \mathbb E R>0.0004,\qquad
3.135<\mathbb E\ell<7.18,\qquad \mathbb E p>0.22978.
$$

The lower square bound comes from the [earlier calculation](../joint/README.md#forcing-squares-and-their-early-routes). The new occupation and frequency tests are stronger when used together.

$$
\begin{aligned}
 b &\le \log 4.35198,\\
 b+\mathbb E R\log(0.60)&\le \log 4.23146,\\
 b+\mathbb E J\log(0.90)&\le \log 4.25964.
\end{aligned} \tag{1}
$$

For example at $b=1.466$ these require more than 4.5% of states with at most three children and more than 15% with $J=1$. The earlier lower bound on square count alone would permit every state to have five children and eight squares. The indicator bound also gives $\mathbb E\ell<5+3\Pr(d=5)-0.0058$ via the first indicator bound and integrality.

## The walk labels

Use the [forbidden-word construction](../../mixing/README.md#which-branches-are-impossible) at memory ten with the extra words, before quotienting. Feed the virtual symbol zero at the child of the initial vertex, then the actual symbols. A physical path never crosses a forbidden edge. Every nonempty trie label has a unique final symbol, which the check recovers from all its incoming transitions.

At a label $s$ and a nonempty subset $y$ of its legal exits, write $e(s,y)$ for the number of perpendicular pairs in $y$ such that both two-step paths to their common diagonal are legal in the automaton. To check the path through exit $a$ towards sibling $b$, rotate the frame by $a$ and look up the transverse symbol in the direction of $b$ in the old frame. If the pair and its diagonal are physically present, deleting earlier neighbors of the current vertex cannot remove the diagonal. Each path exists in its own branch. Consequently

$$
\ell\le e(s,y)\le 5+3\mathbf1_{\lvert y\rvert=5},\qquad
J_*(s,y)=\mathbf1\{e(s,y)<5+3\mathbf1_{\lvert y\rvert=5}\}\le J.
$$

The pair bound counts eight transverse pairs when all five directions are available. Removing a transverse direction loses three pairs, removing the straight direction loses four, and with three or fewer children there are at most three pairs. Write $e_*(s)$ for the count on the full legal row, an upper bound even when some exits are omitted.

These arguments extend to physical limits. One can retain the extra trie labels throughout the closure, or embed any finite ordered prefix with the labels induced by its physical approximants. The finite-prefix bounds below are uniform in the starting label. No stochastic independence of the labels is used.

## Six integer certificates

For each line separately the [checker](square_cut.cpp) constructs positive integer weights and verifies, for every legal nonempty subset $y$ at every nonempty label,

$$
 C_d t^X\sum_{a\in y} W_{\delta(s,a)}\le Q W_s,\qquad d=|y|.
$$

The coefficients $c_d$ are the [degree caps](../physical/review/README.md#4-auditing-the-original-constants) for $p\sum_i p_i$. Their numerators over $10^7$ are $1715730,2117852,2299808,2403682,2470880$ for $d=1,\ldots,5$.

| $C_d$ | $X$ | $t$ | $Q$ |
|---|---|---:|---:|
| $c_d$ | $J_*$ | 0.13 | 0.98820 |
| $c_d$ | $R$ | 0.01 | 0.99812 |
| $1$ | $0$ | 1 | 4.35198 |
| $1$ | $R$ | 0.60 | 4.23146 |
| $1$ | $J_*$ | 0.90 | 4.25964 |
| $c_d$ | $e_*$ | 1.20 | 3.70215 |

In all lines one may replace $X$ by its physical counterpart $J,R,0$ or $\ell$ as appropriate. This only decreases the left side. For the $C_d=1$ lines, the log-sum inequality for any step distribution $a$ gives

$$
 H(a)+X\log t+\sum_i a_i\log W_{\delta(s,i)}-\log W_s\le\log Q.
$$

Telescope over $n$ steps and divide by $n$. The endpoint term is uniformly $O(1/n)$. Stationarity and zero score give (1). Jensen gives $\mathbb E p\ge\exp(-b)\ge1/4.35198>0.22978$.

For the $c_d$ lines, Cauchy–Schwarz with $h=\sqrt{pW}$ gives $(p\sum_i h_i/h)^2 t^X\le Q$. The same telescoping argument gives $2\mathbb E[H(a)+\log p]+\mathbb E X\log t\le\log Q$. Apply zero score and

$$
 0.98820^{5000}<0.13^{29},\qquad
 0.99812^{2500}<0.01,\qquad
 3.70215^{50}<1.20^{359}.
$$

All three frequency conclusions are strict. On physical paths failing any of these three strict tests empirically, the sum of products of the true $p$ values decays exponentially with length. Indeed the tilted derivative sum is at most $Q^{n/2}$ times the bounded endpoint ratio, and the offending paths have tilt at least $t^{nu/2}$ at cutoff $u$. Their rate is at most $\sqrt{Q/t^u}<1$. The three unweighted rows likewise bound the path weight exponentially on paths exceeding their corresponding right side in (1) by any fixed positive margin. Sum the products of $t^X$ first and use the assumed lower bound on the empirical log loss plus tilt.

## Replay

Run `bash consistency/feasibility/walk_check.sh` from the repository root with Bash, GNU C++17, GNU core utilities and Python 3.11 or later. The [record](walk.log) covers 1,507,392 nonempty labels and 22,455,479 nonempty subsets per line. Floating point proposes the weights only. The final pass checks all subsets directly. Weights are at most $2\cdot10^{12}$, sums are at most $10^{13}$ and cross products are below $2\cdot10^{33}$ in signed 128-bit arithmetic. This check gives necessary conditions for equality. It leaves the unit-activity mixing problem open.

# A signed test using the five conditional occupations

We retain the [two walk labels, reference occupations and weight](README.md#more-deletions-at-the-reference-occupations). This gives a sufficient estimate for the actual first-return sum in terms of a linear expression in the changes of the child log vacancies, with an explicit cost for their dispersion. The coefficients depend only on the walk labels. The estimate permits large changes in the individual occupations.

## One step

Work at a physical nonleaf $s$. Let $J$ be the full set of child symbols in the memory-ten row. Write $P$ for the reference occupation there and $P_j$ for the reference occupation after symbol $j\in J$. Write $p$ for the actual occupation and $p_j$ for the actual child occupation in its ordered graph. Set $p_j=0$ for absent children. Both occupation equations hold on $J$ with this convention.

Let $K\subseteq J$ be the symbols also allowed by the memory-twelve trie. All actual children lie in $K$. Use the reference weight $W_j$ at the corresponding successor even if an allowed edge is absent. Define
$$
B=\sum_{j\in K}W_j,\quad c_s=PB/W_s\le c=0.997443,\quad
\pi_j=\begin{cases}W_j/B&j\in K,\\0&j\notin K.\end{cases}
$$
In particular $\pi$ includes the full set of retained transitions. Define
$$
\delta_j=\log\frac{1-P_j}{1-p_j},\qquad r_j=\frac{1-P_j}{P_j},\qquad
A_s=\sum_{j\in J}[\pi_j r_j-(1-P)]\delta_j. \tag{1}
$$
An absent child still contributes its vacancy shift. For example an exit ruled out by the longer history contributes $-(1-P)\log(1-P_j)>0$.

Put $m_j=p_j/P_j$, $X=\sum_j\pi_j m_j$ and $Y=\sum_j\pi_j\sqrt{m_j}$. Both averages are positive. Use the corrected weight $H_s=W_s\sqrt{p/P}$ and the following cost, where $D(P\Vert p)$ denotes Bernoulli relative entropy.
$$
L_s=2\log(c/c_s)+D(P\Vert p)
+\sum_j\pi_j r_j(e^{-\delta_j}-1+\delta_j)
+(X-1-\log X)+\log(X/Y^2). \tag{2}
$$
Every summand is nonnegative. The last uses Cauchy–Schwarz. Then
$$
2\log\frac{p\sum_{\rm actual}H_j}{H_s}=2\log c+A_s-L_s . \tag{3}
$$

To prove this, the odds equations give $\log[p/(1-p)]-\log[P/(1-P)]=-\sum_j\delta_j$. Consequently
$$
\log(p/P)=-(1-P)\sum_j\delta_j-D(P\Vert p).
$$
Also $m_j-1=r_j(1-e^{-\delta_j})$. Expand
$$
2\log Y=\sum_j\pi_j(m_j-1)-(X-1-\log X)-\log(X/Y^2).
$$
The ratio on the left of (3) before the logarithm is $c_s\sqrt{p/P}\,Y$. Substitution proves the identity.

## All return lengths

The ratio $H_s/W_s$ lies in $[\sqrt{2/33},\sqrt{33/2}]$ because the two occupations at the current occurrence are both between $1/33$ and $1/2$. Move along actual children with probabilities $Q^H_s(j)=H_j/\sum_{\rm actual} H_j$. Stop at a leaf or the first completion. For every path to a first completion, of length $k$ and ending at $y$, telescoping (3) gives
$$
w(\gamma)\frac{H_y}{H_s}
=\Pr_s^{Q^H}(\gamma)c^k
\exp\left(\tfrac12\sum_{u\prec y}(A_u-L_u)\right).
$$
Thus the **actual** sum for all first returns satisfying $\sum_{u\prec y}(A_u-L_u)\le0.005k$ contracts in this weight by at most
$$
c^2 e^{0.005}<0.9999 .
$$
Indeed $k\ge2$, the stopping probabilities sum to at most one and $c^2/(1-0.005)<0.9999$. It suffices even to check this condition with any subset of the nonnegative costs in (2). There is no bound on the remaining returns here.

For every [stationary lift](README.md#a-necessary-gain-at-zero-score) of score zero,
$$
\mathbb E A_s
= -2\log c+\mathbb E L_s+2\mathbb E D_{\rm KL}(a\Vert Q^H_s)
>0.00512+\mathbb E L_s+2\mathbb E D_{\rm KL}(a\Vert Q^H_s). \tag{4}
$$
Indeed the stationary mean of the log ratio in (3) is the score plus the indicated mean relative entropy. This formulation puts the unknown signed term entirely on the child vacancies. The shifts on the arms refer to successive deletions from one region. They can be constrained jointly by the [physical corner relations](walk.md#a-physical-conflict).

## A physical test at a source

A one-step bound with this correction already fails at a source for $E_{9,6}$. Take the **induced** graph on the following 17 sites.

* Start with the ordered path $(-1,0,0),(0,0,0),(0,1,0),(0,2,0),(1,2,0),(1,2,-1),(1,1,-1)$. Take the first root edge first in the root order. Start the frame at the identity and follow `10143` after that edge.
* Keep the four arms $(1,0,-1),(1,1,-2),(0,1,-1),(2,1,-1)$ at the last site of the path.
* Keep the six sites $(2,0,-1),(1,-1,-1),(1,0,-2),(0,1,-2),(-1,1,-1),(2,1,0)$ in its second shell.

The [direct check](shifts.py) replays the deletions and verifies that the four arms and all six sites survive. The moving-frame order on the available arms is $0,3,4,1$. There are exactly nine paths to the six sites. Arms 4 and 1 each have two exits and both offer a shared corner. The number of independent sets containing each indicated vertex and the full count are as follows. Delete the source before computing the first arm, then delete each earlier arm in order.

| Vertex | Containing | Total |
|---|---:|---:|
| Source | 64 | 218 |
| 0 | 24 | 154 |
| 3 | 30 | 130 |
| 4 | 20 | 100 |
| 1 | 16 | 80 |

This is raw row 434728 projecting to row 24367. The checker uses the recorded weights at step 31 and the certified occupation intervals. With the lower endpoint for the parent reference and the upper endpoint for each child reference, it rounds each square root down to a multiple of $10^{-10}$. This proves
$$
\frac{p\sum W_j}{W_s}>1.61,\qquad
\frac{p\sum H_j}{H_s}>1.056 .
$$
In the second test each term is $(W_j/W_s)\sqrt{p\,p_j P/P_j}$. These are physical failures for the two proposed one-step inequalities. The same child weights appear later as parent weights. Neither expansion alone obstructs a bound across a complete return.

## A control and a count of sufficient tests

For $d=|K|$, an upper bound on the **squared** one-step ratio in $H$ is
$$
G_d\sum_{j\in K}\frac{P}{P_j}\frac{W_j^2}{W_s^2},\qquad
10^6(G_0,\ldots,G_5)=(0,166667,211786,229981,240369,247088)
$$
where the entries are indexed in order from 0 through 5. This is the [degree inequality](../degree.md#one-vertex) applied with the absent children set to zero. The [scalar check](shifts.py) verifies that each $G_d$ bounds $d(1-t)t^d/(1+t^d)$ on $[1/2,1]$. At the straight path `00000` the raw state is 10 and continues to itself on 0. The ratio there is below **0.9987** for all actual child sets and occupations.

On the joint walk the [verifier](physical.cpp) counts rows whose squared bound is at most $0.9999^2$. It rounds $P$ up and $P_j$ down from the certified intervals to multiples of $10^{-9}$. It rounds each $W_j/W_s$ up at that scale, rounds up the resulting summand and finally the product with $G_d$. It checks that the rounded weight ratios are at most 34, and the rounded reference denominators at least $\lfloor10^9/34\rfloor$ in billionths. This keeps every product below $2^{104}$, with signed 128-bit intermediates. The rounded summands scaled by $10^9$ and their sums fit in signed 64 bits.

| Available in joint walk | Certified | Remaining |
|---:|---:|---:|
| 0 | 62,868 | 0 |
| 1 | 792 | 560,376 |
| 2 | 231 | 2,151,368 |
| 3 | 721 | 4,528,316 |
| 4 | 11,922 | 4,931,511 |
| 5 | 22,318 | 3,786,041 |

This inexpensive sufficient test leaves most rows unresolved. Row counts do not describe the frequencies in a stationary law. A future test can group consecutive steps, keeping the shifts on common sites consistent through the two routes. The [replay](README.md#replay) checks the two examples and the table.

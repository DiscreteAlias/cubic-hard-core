# Joint occupations forced by stationary propagation

At unit activity use the [prescribed orders](../../mixing/README.md#which-branches-are-impossible) below the first edge on arbitrary finite induced cubic regions. The [stationary criterion](../physical/stationary.md) says failure of strong spatial mixing would require exact balance of branching entropy and mean log loss. We derive two consequences.

1. [The branching probabilities themselves](flow.md) can be required to come from one signed response on the same joint law of occupations. Reordering the neighbors must preserve total flow between two nested vacancy sets. The proof constructs a stationary optimizer with this property if mixing fails.
2. **Every physical stationary equality law** must encounter many lattice squares and appreciable changes in neighbor occupations under conditioning. This holds irrespective of whether its own steps have been obtained from a signed response.

[Five-site reduction](projection.md). For the signed optimizer all six necessary tests below use only vacancy moments of sets of at most five sites within radius two. The early-route probability is linear in the signed data when ordinary probabilities are fixed. These results leave open whether any stationary optimizer attains zero.

## What is forced

At the current site $v$ write $G$ for the remaining region, $N=\{u_1,\ldots,u_d\}$ for the present neighbors in order, and

$$
G_i=G-\{v,u_1,\ldots,u_{i-1}\},\qquad
b_j=P_{G-v}(u_j=1),\qquad p_i=P_{G_i}(u_i=1).
$$

In the physical closure use limits of these quantities. A **square** here is an unordered transverse pair $i<j$ for which $x=u_i+u_j-v$ is present. Both $v,u_i,x$ and $v,u_j,x$ occur as paths. The first is called the early route. Let $p_{ix}$ be the true probability at the end of that route after the prescribed earlier neighbors of $u_i$ have also been deleted.

| Quantity | Necessary value under equality |
|---|---:|
| Mean number of squares $\mathbb E\ell$ at a state | $>3.135$ |
| Probability $\theta$ that two successive steps take an early route | $>0.2028$ |
| $\mathbb E A$ where $A=\sum_{\rm early}p_i p_{ix}$ | $>0.0733$ |
| $\mathbb E B$ where $B=\sum_j\log(b_j/p_j)$ | $>0.0744$ |
| $\mathbb E\sum_j(b_j-p_j)$ | $>0.00225$ |
| $\mathbb E L$ where $L=\log[P_{G-v}(N\text{ vacant})/\prod_j(1-b_j)]$ | $>0.00232$ |

All logs are natural. For $\theta$ draw the action from the stationary conditional law given the current tree at each step. Equivalently use its conditional mean as transition probabilities. This cannot reduce the score by concavity of entropy and cannot give a positive score by the pressure bound. The other entries depend only on states. In particular $A$ is a sum of message products, distinct from a probability of sampling paths.

A product law on the neighbors after vacating $v$ has $L=B=0$. Even approximate factorization with mean $L\le0.00232$ is excluded. These are restrictions on joint data. Excluding one artificial choice of joint data for a tree does not exclude its other possible lifts.

### Carrying the common exterior

At each occurrence retain the joint law of occupations in every finite graph ball of its component, with its geometry. Take the closure of the augmented physical trees. This is compact by the same diagonal argument as for the underlying tree and projects onto the original closure. The entire child law on a radius-$r$ ball is obtained by conditioning the parent on vacancy of $v$ and the earlier siblings and restricting to the corresponding sites within radius $r+1$. All such conditioning probabilities are at least $2^{-6}$ since $k$ vacancies have probability at least $2^{-k}$. Thus the identities hold on limits. Two routes around a square are restrictions of the same law with different vacancy events.

Every stationary law on the original pairs of trees and actions has a stationary lift to these extra unsigned marks. Start with any lift of its tree marginal, obtained by lifting finite atomic approximations and taking a subsequential limit. At each step sample the original conditional law of the action given the projected tree, then take the indicated step. Every resulting pair law projects to the original stationary law. Average the pair laws in time and take a weak limit. Telescoping against continuous functions of the augmented tree proves stationarity and the projection is unchanged. This argument needs no continuity of the conditional action kernel. The bounds for $B,L$ hold for every such lift.

## A shared square changes the odds

Pointwise in every physical region,

$$
B\ \ge\ \sum_{\rm early}\log\left(1+p_i\frac{p_{ix}}{1-p_{ix}}\right)
\ \ge\ \sum_{\rm early}p_i[-\log(1-p_{ix})]\ \ge\ \frac{67}{66}A. \tag{1}
$$

To see the first inequality fix $i<j$ and put $F=G_i$. Write $b=P_F(u_j=1\mid u_i=0)$ and $c=P_F(u_j=1\mid u_i=1)$. In $F-\{u_i,u_j\}$ let $E_i,E_j$ denote vacancy of the remaining neighbors of the corresponding sites. Counting the four branches gives the joint odds ratio

$$
\frac{c/(1-c)}{b/(1-b)}=\frac{P(E_i\cap E_j)}{P(E_i)P(E_j)}.
$$

This ratio is at least one by [positive association in the staggered order](flow.md#compactness-of-local-responses). Both events concern vacancies on just one sublattice. For a square both require $x$ vacant. Apply the same association **after** deleting $x$. With $\xi=P_{F-\{u_i,u_j\}}(x=1)$, the ratio is at least $1/(1-\xi)$. Consequently

$$
\frac{c}{b}\ge\frac{1}{1-(1-b)\xi},\qquad
(1-b)\xi=P_{F-u_i}(x=1)\ge p_{ix}.
$$

The last inequality holds because each earlier neighbor deleted at $u_i$ is on the sublattice of $x$. Conditioning such sites vacant can only reduce its occupation. Thus

$$
\frac{P_F(u_j=1)}{P_{F-u_i}(u_j=1)}
=1+p_i(c/b-1)\ge1+p_i\frac{p_{ix}}{1-p_{ix}}.
$$

For pairs without a square keep the bound one. Multiply over predecessors of each $j$, then over $j$. Concavity of log gives the second inequality in (1), and $-\log(1-y)\ge y+y^2/2$ with $p_{ix}\ge1/33$ gives the third. The first inequality is sharp on the single four-cycle, where $p_i=b_j=2/5$, $p_j=p_{ix}=1/3$ and $b_j/p_j=6/5$.

Finally $b_j\ge p_j\ge1/33$, and the all-vacant probability in the cavity equals $\prod_j(1-p_j)$. Integrating from $p_j$ to $b_j$ gives $L\ge B/32$ and $\sum_j(b_j-p_j)\ge B/33$.

## Forcing squares and their early routes

The two certificates below use the [memory-eight walk construction](../../mixing/README.md#which-branches-are-impossible) with extra words enabled. Its row contains all actual children, possibly with extras. We use the [degree caps](../physical/review/README.md#4-auditing-the-original-constants)

$$
p\sum_i p_i\le c_d,\qquad
10^7(c_0,\ldots,c_5)=(0,1715730,2117852,2299808,2403682,2470880).
$$

For nonnegative edge factors $w_i$, suppose positive weights $W$ on finitely many labels satisfy $c_d\sum_i w_i W_i\le QW$ at every allowed transition. For $h=\sqrt{pW}$, Cauchy–Schwarz gives

$$
\left(\frac{p\sum_i\sqrt{w_i}h_i}{h}\right)^2
\le p\left(\sum_i p_i\right)\frac{\sum_i w_i W_i}{W}\le Q.
$$

At each step Jensen's inequality on the chosen distribution gives
$H(a)+\log p+\frac12\sum_i a_i\log w_i+\sum_i a_i\log h_i-\log h\le\frac12\log Q$.
Under equality the first two terms have zero mean. Summing in time, the bounded log weights telescope. Thus the limiting mean of $\log w_i$ is at most $\log Q$. This argument also permits a label initialized arbitrarily and then updated along the sampled path.

### Counting all squares

Put $K=\sum_i d_i$, the number of grandchildren. The number of transverse pairs is at least $\binom d2-\lfloor d/2\rfloor$. Each missing square for such a pair removes two distinct possible grandchildren, one from each of its two routes. No other pair uses either of these ordered paths. Consequently

$$
\ell\ge l(d,K)=\max\{0,\tbinom d2-\lfloor d/2\rfloor-\lfloor(5d-K)/2\rfloor\}.
$$

[The square count check](squares.cpp) uses the 29,254 multiset classes. A label is the class and the actual degree. It checks $w_i=(24/25)^{l(d,K)}$ with $Q=0.87987$. For each child occurrence, a dynamic program either skips it or retains it with each possible degree from zero through its class degree. For each $(d,K)$ it keeps the greatest attainable sum of child weights. Processing $d$ downwards ensures each occurrence is used at most once. This covers every physical instance, even when successor classes repeat. Since $Q^{200}<(24/25)^{627}$, we obtain $\mathbb E\ell>627/200$.

### Marking an early route

[The route check](routes.cpp) keeps the raw 119,123 nonempty trie labels. After taking a step to $u_i$, mark in its frame the transverse directions parallel, with sign, to later present siblings $u_j-v$. The next step is marked precisely when it completes an early route. An opposite sibling is parallel to the incoming axis and contributes no mark. The second step exists exactly when the diagonal is present, because the deletions in forming $G_i$ cannot delete that diagonal. The definition commutes with every signed coordinate permutation, including reflections.

Let $I$ be the indicator of taking a marked step, starting with no marks. Check $w_i=b^d t^I$ by considering every nonempty subset of available symbols and all 16 incoming masks, with no quotient on directions. The new mask is recalculated in the integer check by projecting each later sibling onto the transverse axes. The missing initial mark costs at most one step. For $m=\mathbb E d$ the telescoping inequality becomes $m\log b+\theta\log t\le\log Q$.

| $b$ | $t$ | $Q$ | Implication |
|---:|---:|---:|---|
| 1 | 0.42 | 0.83867 | $\theta>507/2500$, by $Q^{2500}<t^{507}$ |
| 1.1 | 0.5 | 1.33032 | $4^\theta\ge 1.1^{2m}/Q^2$ |

### From sampled routes to true occupation products

Let $U=\sum_{i,x}p_i p_{ix}$ over **all** two-step routes, with one term per occurrence. We have $U\le c_5d$ by applying the cap at each child. Under the stationary transition kernel the probabilities $r_{ix}$ of the two-step paths given the current state are products of successive transition probabilities. The expected log of $p_i p_{ix}/r_{ix}$ along the selected path is zero by stationarity and the score identity applied twice. Jensen's inequality on positive-probability paths, then on states, gives

$$
\theta\log4\le \mathbb E\log(U+3A)\le\log(c_5m+3\mathbb E A).
$$

Together with the second route check,

$$
3\mathbb E A\ge \frac{1.1^{2m}}{1.33032^2}-c_5m>3(0.0733).
$$

For the last step $2\log(1.1)>s=0.19062$ by the first three terms of $4\operatorname{atanh}(1/21)$. Use the tangent $e^{sa}(1+s(m-a))$ to $e^{sm}$ at $a=4.355$. Its linear factor is positive on $[0,5]$. Lower bound $e^{sa}$ by its Taylor sum through degree eleven and check the resulting affine inequality at zero and five. Equation (1) gives the remaining entries of the table.

## Uniform decay outside these bounds

On any physical recursion starting below the initial edge, sum $\prod_{j=0}^{n-1}p(x_j)$ over paths of length $n$ violating any one of the six strict cutoffs empirically. Use the $n$ strict ancestors for state means and the $n-1$ successive step pairs for the route frequency. This restricted sum is at most $C\rho^n$ for uniform $C<\infty$ and $\rho<1$.

Indeed for the first two bounds telescope the corresponding tilted inequalities along paths. The products of $\sqrt{w_i}$ are at least $t^{n b_0/2}$ for a violating path with cutoff $b_0$ in the corresponding test. Thus the rate is at most $\sqrt{Q/t^{b_0}}<1$. For any of the other four tests, suppose no uniform exponential bound holds. The [physical polynomial bound](../physical/review/README.md#1-the-exact-physical-derivative) then gives a sequence of lengths tending to infinity and starting states with restricted sums $Z_n>0$ and $\log Z_n/n\to0$. Normalize the restricted path weights to a probability law. At each prefix take the conditional next-step distribution. The average laws of augmented states and these actions have stationary subsequential limits by telescoping. Their scores are $\log Z_n/n$ by the entropy chain rule. The corresponding non-strict violation passes to the limit by continuity, contradicting the table. Finally a finite union costs a constant factor.

## Reproduce

From the repository root run

~~~sh
OMP_NUM_THREADS=3 bash consistency/joint/replay.sh
~~~

This needs GNU C++17 with OpenMP, Python 3.11 or later, Bash and GNU core utilities. [Recorded output](verified.log) includes 1,451,850 feasible count tests and 28,971,504 subset and mask comparisons per route check. Floating point only proposes weights. Each integer weight is positive and at most $2\cdot10^{12}$, so the five-term sums fit in 64 bits. The largest cross products are below $4\cdot10^{35}$ in the square check and $4\cdot10^{32}$ in the route checks, within signed 128 bits. [The rational check](check.py) verifies all scalar comparisons and enumerates every induced subset of a unit cube containing a specified root. These small examples check the signs, conditioning, finite source term and sharp four-cycle identity. The general conclusions use the proofs above.

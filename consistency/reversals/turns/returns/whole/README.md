# A complete turn with both routes to each corner

For five-child sources, the [consecutive-step estimates](../five/README.md) give contraction on uninterrupted runs. The [induced tube](../five/tube.md) shows why the unrestricted estimate cannot rely on a uniform upper bound on each product $G$.

At activity one use the [specified orders](../../../../../mixing/README.md#which-branches-are-impossible) on physical recursions with at least five preceding edges. Write $i$ for an arm of the source $s$ and $x$ for an exit of the arm. Each occupation is in its actual ordered graph. Write $I(s,i,x)$ for the indicator of the [shared turn $E_{9,6}$](../../shell/full.md).

**Theorem.** Put $\gamma=1.1153$. At every four-child source,
$$
 \sum_i p_i\sum_x\gamma^{I(s,i,x)}p_{ix}\ \le\ 0.999982. \tag{1}
$$
An empty inner sum may be replaced by $1/16$. This is a bound on the **entire** two-step sum in weight $p$. Every path completing the event receives a factor greater than one, and all unmarked paths are included. If a completion is possible, removing the multiplier gives a bound of 0.97125.

Independent choices of exit occupations can violate (1). Exactly 25 labeled geometries need more than the separate arm bounds below. A [weight for overlapping pairs](#a-weight-for-overlapping-pairs) uses this result to account for the signed occupation costs in a [first-return estimate without a cutoff](#first-returns-without-a-horizon). Five-child sources can still give expansion.

A [comparison with the five-site height](excess.md) shows that at zero score, more than $1/1246$ of completions would have to be followed by another one within 20,000 steps on a return with $5F>7L+2$. It also gives a sufficient test that charges only the excess over a product threshold.

A [shorter proof by supporting planes](planes/README.md) allows every shared exit of a turning arm with at most three exits at a four-child source. It removes the conditions on shell size and incoming symbol and needs no history census. The narrower event remains the one used in the return estimates below.

## Separate arms

At an arm with $d>0$ exits put $x_j=p_{ij}$, and take $c_j=\gamma$ on the $r$ marked exits and 1 otherwise. Its contribution is
$$
 F(x)=\frac{Q}{1+Q}\sum_j c_j x_j,\qquad Q=\prod_j(1-x_j).
$$
Set $v=(Q\prod_j c_j)^{1/d}$. By arithmetic-geometric mean
$$
 F\le\frac{v^d}{\prod c_j+v^d}\Big(\sum c_j-dv\Big).
$$
By differentiation the maximum of the right side is $M=t^{d+1}/\prod c_j$, where $t$ is the positive solution of
$$
 t^{d+1}/\prod c_j+(d+1)t=\sum c_j .
$$
There is an exact loss formula. With $z_j=c_j(1-x_j)/t$ and $\phi(z)=z-1-\log z$, use $M/Q=t/\prod z_j$ to obtain
$$
 M-F=p_i\,t\left[\phi(1/\prod_j z_j)+\sum_j\phi(z_j)\right].
$$
The logs cancel. This quantifies the loss due to shifts in the individual conditional log vacancies.

The [integer check](corners.py) encloses the positive root by bisection and rounds the resulting upper bound on $M$ up in millionths. A leaf contributes at most $1/32$ with the stated convention. The [table](corners.log) gives unmarked bounds of 0.247088 for $d\le5$ and 0.229981 for $d\le3$. If a completion is possible, at least one arm has $d\le3$. This gives the unweighted bound $3(0.247088)+0.229981<0.97125$.

## Where independent choices fail

The [history check](../../geometry/README.md) covers every available second shell by 21 maximal masks, indexed by the incoming symbol and missing arm. Take every subset, deduplicating within each such index. All arms see the same shell because deleting earlier siblings cannot remove a second-shell site. Count a path on each incident arm. Mark only shared exits on eligible arms using the degree exceptions and the thresholds on paths and distinct sites. A source without marks has bound $4(0.247088)$.

The remaining 114,969 labeled masks give 547 sorted lists of $(d,r)$ pairs. All except one list have sums of bounds at most 0.999063. The exceptional list
$$
 (3,2),\ (3,2),\ (3,3),\ (5,0)
$$
occurs 25 times. Give the two marked probabilities in each $(3,2)$ arm the value 0.334 and its other probability 0.257. Take 0.3075 throughout $(3,3)$ and 0.208 throughout $(5,0)$. The arm odds equations hold by construction and the sum exceeds 1.0003 in the independent relaxation.

## Conditional inequalities on a shared corner

Write $x$ for the early arm's occupation at a corner. When that corner is first on the late arm, write $y$ for its late occupation and set $a=0$. When it is second there, write $a$ for the first exit probability and $y$ for the corner probability after vacating that first exit. With $Q'$ the product of late exit vacancies,
$$
 x\le R=\frac{1/2-(1/2-y)(1-a)}{1+Q'}. \tag{2}
$$
Indeed undo the early arm's preceding exit deletions. Those sites share the parity of the corner, so this can only increase the corner occupation by the [signed covariance identity](../../../../physical/response.md#a-derivative-with-no-cancellation). Now delete the intervening arms, of opposite parity, again giving a weak increase. The resulting occupation before deleting the late arm is its vacancy probability $1/(1+Q')$ times the corner occupation after deleting it, since the corner requires that arm vacant. In the second-exit case condition on whether the preceding exit is vacant. Its occupied branch gives probability at most $1/2$, because the corner is either forced vacant or has an ordinary marginal in a smaller graph. This proves (2).

Subtract $\mu x$ from the early contribution and add $\mu R$ on the late arm. The modified sum dominates the original. The last case uses two different corners of one early arm and two different later arms. The chosen exits are marked on both routes. When second on the late route the preceding exit is unmarked. Caps are in millionths.

| Early $r$ | Late $r$ | Pairs | Late position | $\mu$ | Early cap | Each late cap | Full cap | Masks |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 3 | 1 | First | .0329 | 238504 | 264703 | 998684 | 20 |
| 3 | 2 | 1 | First | .0193 | 250921 | 253393 | 999791 | 2 |
| 3 | 2 | 2 | Second | .0143 | 247960 | 252467 | 999982 | 3 |

The full column includes 247088 for the five-exit arm and 248389 for each untouched three-exit arm. For each of the six modified arm bounds, multiply the cap minus the modified expression by $1+Q$ of that arm. The resulting polynomial has degree at most two in each variable. The checker evaluates at $0,1/4,1/2$ in each coordinate. In one coordinate the Bernstein coefficients on $[0,1/2]$ are the endpoint values and twice the midpoint value less half the sum of the endpoints. Convert in all three coordinates and split at midpoints by averaging neighboring coefficients, with a common positive rescaling to retain integers. A box passes when every coefficient is positive, since the basis is nonnegative and sums to one.

## A weight for overlapping pairs

This construction uses one previous edge. Start fresh with no such edge. On moving into $s$ from $u$ define
$$
 Z_s(u)=\sum_i p_i\gamma^{I(u,s,i)},\qquad h(s;u)=p_s\sqrt{Z_s(u)} .
$$
Use $I=0$ without a previous edge and $Z_s=1/16$ at a leaf. Write $h_0$ for the fresh weight. Since $p$ is between $1/33$ and $1/2$, all weights lie between $1/(33\sqrt{33})$ and $1$. At a completion the previous vertex had at most three children and cannot start a pair. Thus $h=h_0$ at the endpoint.

Put $B_s=\sum_i p_i Z_i(s)$. At a nonleaf form two probability vectors
$$
 \alpha_i=\frac{p_i\gamma^{I(u,s,i)}}{Z_s(u)},\qquad
 \beta_i=\frac{p_iZ_i(s)}{B_s},\qquad
 C_s=B_s\left(\sum_i\sqrt{\alpha_i\beta_i}\right)^2 .
$$
Here $C_s$ can depend on the previous edge. Direct substitution gives
$$
 \frac{p_s\sum_i \gamma^{I(u,s,i)/2}h(i;s)}{h(s;u)}=\sqrt{C_s}.
 \tag{3}
$$
Cauchy–Schwarz gives $C_s\le B_s$. The table follows from (1) and the unmarked arm bounds. It uses **every exit** of every arm. In particular the only possible expansion is at a five-child source.

| Children at $s$ | Upper bound on $C_s$ |
|---|---:|
| 1 through 3 | $0.247088\deg(s)$ |
| 4, no marked paths | 0.988352 |
| 4, marked paths | 0.999982 |
| 5 | 1.235440 |

For the connection to [signed occupation costs](../reference/shifts.md), let $H$ be the earlier square-root weight, $Q^H_s(i)$ proportional to $H_i$ on the actual children and $f(s;u)=h(s;u)/H_s$. Write $A_s,L_s$ for the signed vacancy sum and its nonnegative costs in that proof, with $c=0.997443$. Equation (3) is equivalently
$$
 \log C_s=2\log c+A_s-L_s+
 2\log\frac{\sum_i Q^H_s(i)\gamma^{I(u,s,i)/2}f(i;s)}{f(s;u)} .
$$
The positive ratio inside the logarithm is bounded above and away from zero. It can be evaluated directly from the physical occupations by (3) without using a reference walk. This identity retains the cost terms and changes the endpoint weight. The extra factor in $C_s/B_s$ measures the disagreement between the incoming and outgoing distributions on arms.

## First returns without a horizon

Normalize the summands in (3) to give transition probabilities $\pi_s(i)$, stopping at leaves. Along a path to its first completion, $I$ is one exactly once. Thus
$$
 \frac{w(\xi) h_0(y)}{h_0(s)}
 = \Pr_s^\pi(\xi)\sqrt{\frac{\prod_{z\prec y} C_z}{\gamma}} .
 \tag{4}
$$
Weights $w$ use strict ancestors, and the product starts with a fresh record. Consequently the following holds over **all lengths**.
$$
 \sum_{\xi\ {\rm first\ completion}} w(\xi) h_0(y)\prod_{z\prec y} C_z^{-1/2}
 \le\frac{h_0(s)}{\sqrt{1.1153}} .
$$
First completions are prefix-free. In particular, for the **ordinary** sum restricted to $\prod C_z\le1.10$ the factor is at most $\sqrt{1.10/1.1153}<0.99312$. The table may replace each $C_z$ by its upper bound to give a sufficient test on degrees alone. This covers every return with no five-child source, and also some with such sources. With no five-child source, (3) even gives exponential decay in the number of steps.

A stronger degree-count version is useful. Let $F$ count strict ancestors with five children and $L$ those with at most three. Every first completion with $5F\le 7L+2$ belongs to a family whose ordinary sum contracts by **0.988**. Indeed the product is at most $1.235440^F 0.741264^L$, and
$$
 1.235440^7 0.741264^5<1,\qquad
 1.235440^2<(1.1153\cdot0.988^2)^5.
$$

To use (4) without a restriction, let $\tau$ be the first completion, taking the contribution to be zero on paths reaching a leaf first. The remaining sufficient test for this particular weight is
$$
 \sup_s\mathbb E_s^\pi\!\left[\mathbf1_{\{\tau<\infty\}}
       \sqrt{\prod_{j<\tau} C_{s_j}}\right]<\sqrt{1.1153}.
$$
It is enough to bound the ordinary sum from $\prod C_z>1.10$ by $0.00688 h_0(s)$. This is an alternative to estimating a middle interval of lengths. We have no such upper bound. The [full criterion](../README.md#the-first-completion-operator) permits different weights.

The same calculation gives a stationary test. For a [stationary physical law](../../../../physical/stationary.md) of score $\sigma$, carry one preceding edge by taking a stationary step before evaluating (3). Draw the next action from the original law conditional on the tree, keeping the same distribution of pairs of consecutive steps as in the event definition. Limits are covered by finite approximation. Take the expectation of the log-sum identity for the summands of (3). The expectation of the log weight difference cancels, so
$$
 \mathbb E\log C_s=2\sigma+\Pr(E_{9,6})\log(1.1153)
       +2\mathbb E D_{\rm KL}(a\Vert\pi_s).
$$
At zero score this forces an excess on five-child occurrences sufficient to cover the other log losses, relative entropy and more than $\log(1.1153)/5258$ from completions alone, by the [previous frequency bound](../../shell/full.md).

## The physical example and verification

On the [17-site example](../reference/shifts.md#a-physical-test-at-a-source), at its specified source, the earlier one-step ratios exceed 1.61 and 1.056. The [exact recursion](example.py) obtains $B_s=85397831/100100000$, a fresh left-hand side of (3) below 0.922303 and
$$
 0.144652266\le Rh_0(s)/h_0(s)\le0.144652267 .
$$
All four first completions occur after two edges. This is one finite region.

The [independent review](audit.md) reconstructs the history masks in the forward direction and uses a different polynomial verification. From this directory with Python 3.11 or later run

~~~sh
python3 -IB corners.py
python3 -IB example.py
python3 -IB forward.py
python3 -IB box.py
~~~

Compare with the [corner calculation](corners.log), [physical example](example.log), [independent geometry](forward.log) and [separate polynomial check](box.log).

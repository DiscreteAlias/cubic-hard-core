# What can the two-ball reversal pay for at zero score?

At activity one a physical edge can reverse the sign of the [ordinary potential](../../feasibility/ordinary.md). This remains true in a component that extends to infinity, even at the largest possible occupation probability of a five-child root. We bound how much such reversals can contribute to an equality law, allowing an arbitrary exterior behind one site.

Use the prescribed moving-frame orders below the first edge. At the current vertex $v$, the back neighbor is gone. A **full forward two-ball** contains all five remaining neighbors and the seventeen shell-two sites adjacent to at least one of them. The core $C$ consists of those 22 vertices and $v$. The offset $-2X$ is outside the core. Let $T$ consist of the present sites outside $C$ adjacent to $C$. They are among 37 possible shell-three sites. Write $G$ for the event that the forward two-ball is full and $|T|=1$. Its sole exit site $z$ is called the gate. It can have one, two or three neighbors in the core.

## The result

Write $\Delta_i=V(x)-V(x_i)$ and $L_i=(998-\Delta_i)_+$ at an edge with chosen symbol $i$. This measures the shortfall from the verified decrease on all 3,596 template edges. On **every physical stationary zero-score law** carrying the ordinary occupations,

$$
\begin{aligned}
\Pr(G)&<1/250,\\
\mathbb E[{\bf1}_G L_i]&\le 94000\log(1.01)<935.34,\\
\mathbb E[{\bf1}_{G^c} L_i]&>62.66.
\end{aligned}
$$

In particular, even granting arbitrary physical data and branching through every one-gate core, an equality law cannot obey $\Delta_i\ge998$ everywhere else. This excludes much more than the original finite list outside $G$. It does not force $\Delta_i<0$ outside $G$ by itself. A small positive decrease also incurs a shortfall. A [separate crossing test](../README.md) forces increases away from the original symbol pair.

The [sharp occupation theorem](peak.md) places **every** five-child state with $p\ge0.4594$ in $G$ almost surely under stationarity. It also supplies an infinite continuation with $\Delta_2<-266000$. The sign reversal is real. Its contribution from $G$ is too small to account for all the shortfall.

Combining the two approaches also [locates upward crossings of zero](cross.md) outside symbol pair $(0,2)$. They must start at an incomplete core or one with at least five exterior sites. The same weight gives an [average bound on the branching distribution](weights.md#a-constraint-on-branching-everywhere) on all rows.

There is a finite-path conclusion. On all finite induced regions, the sum of true path weights over length-$n$ paths with $\sum_{j<n}{\bf1}_{G^c} L_{i_j}\le62n$ decays uniformly exponentially. No stationary hypothesis is needed for this statement.

## A weighted bound for ordinary steps

Use $t=-\log(1-p)$ and $Q=1.01$. The [integer weight check](weights.md) on the memory-ten walk graph supplies a positive $H_s(t)$ at every label $s$, bounded away from zero, with

$$
p\sum_i H_{s_i}(t_i)\le Q H_s(t),\qquad
H_s(t)\le\min(0.66,2.85t).
$$

For a full forward two-ball, all five children still have five children each. Earlier sibling deletions leave the second shell untouched. Hence both levels are full in the legal walk graph. In this case $H_s(t)\ge0.20$ whenever $0.596\le t\le0.616$. We verify this interval for $G$ below. The allowed factor $Q$ exceeds one. The proof needs a separate saving at the gate.

## Summing the paths that reach the gate

Suppose $G$ holds and work first in a finite region. In the graph with $C$ deleted let $r$ be the occupation odds at $z$. Thus $0<r\le1$. Conditional on the core configuration, the exterior contributes a common factor times

$$
1+r\,{\bf1}\{F\text{ vacant}\},\qquad F=N(z)\cap C.
$$

The common factor is the exterior partition function with $z$ vacant. Let $m=|F|$. The occupation probability at $v$ is

$$
p(r)=\frac{131072+2^{17-m}r}{285171+B_F r},
$$

where $B_F$ counts core independent sets vacating $F$. It decreases in $r$. For each of the 37 possibilities the [core check](gates.py) proves $0.596\le-\log(1-p(r))\le0.616$ from the two endpoints.

Condition on vacancy of $v$ and the neighbors preceding exit $i$. Let $d_i,e_i$ be the core counts with this condition, respectively without and with vacancy of $F$. Write $i^+$ for the next prefix, including vacancy of $i$, also for the last exit. The conditional probability that $z$ is occupied is $\rho_i=r e_i/(d_i+r e_i)$. Both $V(x)$ and $V(x_i)$ are ratios of two affine functions of $r$. For the latter count in the conditioned core, with the rotated child star. Both endpoints have five children.

Consider all paths from $v$ starting through $i$ and stopping at $z$. Include the probability at $z$ in the product. By the [same-parity derivative identity](../../physical/response.md#a-derivative-with-no-cancellation), their total weight is exactly

$$
M_i(r)=p(r)|\partial_{\log\lambda_z}t_i|
=p(r)(\rho_i-\rho_{i^+})
=p(r)\frac{r(e_i d_{i^+}-e_{i^+}d_i)}
 {(d_i+r e_i)(d_{i^+}+r e_{i^+})}.
$$

Indeed $t_i$ is the log ratio of consecutive partition functions. The exterior odds scale linearly in $\lambda_z$. The difference is nonnegative by equal parity of $i$ and $z$, also checked by the counts. The identity sums every possible route through the core, including long detours.

Take **one further step**, from $z$ to a neighbor outside $C$. For any arrival history, no exterior vertex other than the gate could have been visited or deleted before this arrival. After deleting $z$ the core disconnects. The exterior children therefore use exactly the exterior probabilities in their induced order, even if core neighbors occur between them. Their messages sum to $-\log r$ by the odds equation. Thus their total endpoint weight is at most

$$
U_m(r)=\min(0.66(6-m),\,2.85\log(1/r)).
$$

This removes all dependence on the exterior beyond its one odds value. A step back into $C$ after deleting $z$ cannot reach the exterior again.

## The exact inequalities at a gate

The two ratios below bound the total weighted contribution through the first exterior step, divided by $H_s(t)$. The first weights a path by the exponential of the shortfall on its **initial edge**. The second leaves it unchanged.

$$
\frac{U_m(r)}{0.20}\sum_i M_i(r)\exp(L_i(r)/94000),
\qquad
\frac{U_m(r)}{0.20}\sum_i M_i(r).
$$

| Core neighbors of $z$ | First ratio at most | Second ratio at most |
|---:|---:|---:|
| 1 | 0.4766 | 0.0306 |
| 2 | 0.9939 | 0.0659 |
| 3 | 0.4891 | 0.0757 |

For each of 512 equal subintervals of $[0,1]$, use the left endpoint for $p$ and the two denominators of $M_i$, the right endpoint for its numerator factor $r$. Bound each potential using both endpoints, since the denominator is positive and the ratio is fractional linear. Round the nonnegative exponent up to units of $1/1000$ and bound its exponential by repeated upward-rounded multiplication by 1.001000501. For $r<1/4$ the constant cap suffices. Otherwise use the left endpoint and $z_0=(1-r)/(1+r)\le3/5$ in the odd series for $2\operatorname{atanh}(z_0)$ through degree 31, with tail at most $4z_0^{33}$. These rational bounds are all in [gates.py](gates.py).

## From blocks to stationarity

No path through a gate encounters another $G$ before leaving $z$ for the exterior. After leaving $v$, a shell-two vertex has at most two inward neighbors plus the gate. At a shell-one vertex all remaining children are shell-two vertices, so two consecutive full levels are impossible. At $z$ itself at least two other potential shell-three sites at distance two are absent. Indeed from any possible $z$, step inward to a core neighbor in $F$. That neighbor has at least four outward neighbors, all potential gates. At least three besides $z$ are absent. Only one missing shell-two offset relative to $z$ could be its excluded back-axis offset.

For each of the two bonuses
$$
b(x,i)={\bf1}_G L_i/94000
\quad\text{or}\quad
b(x,i)={\bf1}_G\log(12.5),
$$
sum over paths of length $n$, multiplying their true weights by $\exp(\sum b)$ and by $H$ at the endpoint. This sum is at most $K Q^n H$ at the start, for a uniform $K$. To see this, cover $n\le24$ by a fixed constant using boundedness and positivity. For greater lengths, use the ordinary one-step bound outside $G$. At $G$, any such path must cross the gate and leave the core, since it cannot revisit any site among the 23 core sites and $z$. Stop just after the step out of $z$. The weight ratios above, including the bonus, are bounded by one. Apply induction to the remaining length, using $Q\ge1$. This proves the claim and allows arbitrary behavior after each crossing.

Dropping the bounded endpoint weights costs a uniform factor. The resulting bound passes to physical limits on every finite prefix using [ordinary joint marks](../../joint/README.md#carrying-the-common-exterior). The gate geometry is determined within graph distance three. For a stationary law sample actions from the conditional kernel and choose an exit accordingly. The log-sum inequality on these paths yields

$$
n\,\mathbb E[H(a)+\log p+b(x,i)]\le n\log Q+O(1),
$$

where $H(a)$ denotes Shannon entropy. Conditioning on the full action before each choice gives a lower bound on path entropy by the sum of expected action entropies. Zero score cancels the first two terms. Use $1.01^{250}<12.5$ and $\log(1.01)<0.01-0.01^2/2+0.01^3/3$. Stationarity of $V$ gives $\mathbb E L_i\ge998$. This proves the three assertions.

Finally, on a path with shortfall at most $62n$ outside $G$, telescoping gives $\sum {\bf1}_G L_i\ge936n-2\|V\|_\infty$. The first path bound gives exponential rate at most $1.01\exp(-936/94000)<1$.

## Reproduction

From the repository root run `bash consistency/reversals/gates/replay.sh` for the entire proof, or `python3 -B consistency/reversals/gates/gates.py` for the core, occupation and tilt checks alone. See [the weight certificate](weights.md) for tools and resources.

The contribution estimate leaves open full two-balls with multiple gates and regions missing sites in the core. The [third passage test](../outside.md) shows that some increases must occur with both endpoints incomplete. No separation of all physical stationary laws or proof of mixing at one follows.

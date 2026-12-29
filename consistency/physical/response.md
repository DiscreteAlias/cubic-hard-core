# Exact aggregate contraction on induced regions

Fix uniform activity one. The regions here are **all finite induced subgraphs** of the cubic lattice. Strong spatial mixing (SSM) means uniform exponential decay of the effect of a change of pins in the distance to the disagreement set, with arbitrary common pins. Use graph distance in the original region. Write $X_v$ for the occupation indicator, $p_G(v)$ for its mean and $t_G(v)=-\log(1-p_G(v))$.

The following four conditions are equivalent.

1. SSM holds.
2. The normalized absolute response $A_G(v)=\sum_{w\in G}|\operatorname{Cov}_G(X_v,X_w)|/(1-p_G(v))$ is uniformly bounded.
3. In every ordered recursion on every such region, the level sums
   $$
   D_k(G,v)=\sum_{|z|=k}\prod_{u\prec z}p_{G_u}(u)
   $$
   decay uniformly exponentially in $k$. Here $z$ is a tree occurrence and $G_u$ is the remaining graph at its strict ancestor $u$. We use $D_0=1$.
4. For some fixed $N\ge1$ and $\eta<1$, each rooted region admits a choice of orders for its first $N$ levels with $D_N\le\eta$.

All factors in a sum are the **actual** marginals in the indicated successively deleted graphs. In particular, the cut values are determined by one underlying region. The [independent cut test](../four/hierarchy.md) allows extra inputs, and the [radius-four obstruction](README.md) uses larger factors. Neither failure settles these four conditions.

## A derivative with no cancellation

Let $u_1,\ldots,u_d$ be the neighbors in any order, $G_i=G-\{v,u_1,\ldots,u_{i-1}\}$ and $\partial_w=\partial/\partial\log\lambda_w$ with the activities initially allowed to vary by site. The [ordered recursion](../../mixing/README.md#from-a-graph-to-a-tree-of-smaller-instances) and differentiation of the partition function give

$$
\partial_w t_G(v)=p_G(v)\left({\bf1}_{w=v}-\sum_i\partial_w t_{G_i}(u_i)\right)
=\frac{\operatorname{Cov}_G(X_v,X_w)}{1-p_G(v)}.
$$

A deleted site contributes zero. Every term ending at $w$ has sign $(-1)^{\|w-v\|_1}$ by bipartiteness. This remains true for nonuniform positive activities, and deletion follows by taking a site activity to zero. Summing absolute values gives the order-independent identity

$$
A_G(v)=p_G(v)\left(1+\sum_i A_{G_i}(u_i)\right).
$$

Equivalently this is the derivative of $t_G(v)$ when log activities on the two sublattices move in opposite directions, increasing on the sublattice of $v$. At one, $a=1/65\le p_G(v)\le b=1/2$ by the odds recursion.

## Passing between the conditions

SSM applied to just one pin bounds each term in $A$ exponentially in its distance from $v$, using the covariance formula for conditioning a binary variable. A ball of radius $k$ contains at most $(2k+1)^3$ sites, so 1 implies 2.

If $A\le M$, the weight $h(G,v)=A_G(v)$ is between $a$ and $M$ and satisfies

$$
p_G(v)\sum_i h(G_i,u_i)=h(G,v)-p_G(v)\le(1-a/M)h(G,v).
$$

Iteration gives $D_k\le(M/a)(1-a/M)^k$, proving 3. Clearly 3 implies 4.

Assume 4. Choose a passing block at the root and choose again independently at each occurrence on its cut. The factors already used stay unchanged because the actual marginals are order independent. With these choices $D_{jN+r}\le\eta^j(6b)^r$ for $0\le r<N$. Choose $0<q<1$ with $\eta\le q^N$. This gives a bound $Cq^k$ at every level. A term in $|\partial_w t_G(v)|$ ending at level $k$ has the product defining $D_k$ times the endpoint probability. It can occur only at $k\ge d_G(v,w)$. Thus

$$
|\partial_w t_G(v)|\le bCq^{d_G(v,w)}/(1-q).
$$

The difference in root probability on switching a single pin at $w$ equals $|\operatorname{Cov}(X_v,X_w)|/[p_w(1-p_w)]$. Its denominator is at least $a(1-b)$. Common pins reduce to deleting the pins and neighbors of occupied pins. A query they force has zero difference. Distances cannot decrease in the remaining graph. Between two feasible assignments first turn off the occupied disagreements in the first, then turn on those in the second, keeping all other pins fixed at each switch. Every intermediate assignment is feasible. Sum the one-pin bounds using the polynomial ball volume, absorbing the polynomial into any slightly slower exponential. This proves 1.

The same reasoning holds at fixed $\lambda>0$ with $a=\lambda/((1+\lambda)^6+\lambda)$ and $b=\lambda/(1+\lambda)$. On a compact positive interval use common bounds. In particular a uniform path estimate for **one** choice of orders suffices, even if the initial vertex costs a bounded extra factor.

## Why even radii can eventually suffice

For a fixed even $R\ge2$ consider a positive weight $H(T,v)$ on each rooted induced mask of the ambient ball $B_R(v)$, up to translation. For every $v\in K\subseteq B_{R+1}(v)$ put $T=K\cap B_R(v)$ and $V_i=K_i\cap B_R(u_i)$ with the same deletion convention. Ask for some order in each $K$ satisfying

$$
H(T,v)>p_T(v)\sum_i H(V_i,u_i).
$$

This finite feasibility test succeeds for some even $R$ **if and only if** SSM holds. Indeed $p_G(v)\le p_T(v)$ for $K=G\cap B_{R+1}(v)$ by [even-shell comparison](README.md). The child masks are exact. The finite list supplies uniform bounds on the weights and a uniform strict contraction factor. Iterating gives 4.

Conversely SSM implies
$$
E_r=\sup_{G,v}|A_G(v)-A_{G\cap B_r(v)}(v)|\ \longrightarrow\ 0.
$$
The contributions beyond ambient distance $r/2$ in each sum are uniformly small by the one-pin estimate. At closer $w$ compare $p_v,p_w$ and $\Pr(X_v=1\mid X_w=1)$ with their truncated values. Truncation pins the exterior vacant. Average over the original exterior with the same conditioning in force, using SSM for each comparison. The error in each quantity is $O(q^{r/2})$ for a uniform $q<1$. Since $\partial_w t_G(v)=p_w(\Pr(X_v=1\mid X_w=1)-p_v)/(1-p_v)$ and $1-p_v\ge 1-b$, the near part costs $O((r+1)^3 q^{r/2})$.

Now use $H(T,v)=A_T(v)$. In any order, $T_i$ and $V_i$ have the same truncation at radius $R-1$ about $u_i$. So the exact response identity gives
$$
A_T(v)-p_T(v)\sum_i A_{V_i}(u_i)\ \ge\ p_T(v)(1-12E_{R-1}).
$$
This is strictly positive for all sufficiently large $R$. The [geodesic calculation](README.md) excludes $R=2,4$ at activity one. Whether $R=6$ succeeds is open. This test involves all rooted masks, including interior holes, and is distinct from maximizing the change under boundary flips at distance six.

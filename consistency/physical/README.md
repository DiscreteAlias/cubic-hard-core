# Why the radius-four upper bound fails on real walks

Two different quantities enter the question of contraction. At each occurrence of the ordered recursion let $G$ be the remaining graph, $v$ the current site and $p=p_G(v)$ its true occupation probability. At activity one the even-radius truncation gives an upper bound
$$
p\le U_r(G,v):=p_{G\cap B_r(v)}(v)\qquad(r\text{ even}).
$$
Here $B_r$ is an ambient Manhattan ball. The bound is sharp when the only information available is the current radius-$r$ region, since that region by itself is an admissible induced graph. For the inequality, condition on the exterior. This can remove only sites in shell $r$. They have the parity of the root, so removing them decreases its probability. More generally removing a site of the opposite parity increases the probability. Both comparisons follow from the [signed derivative identity](response.md) or the staggered monotone coupling.

**Result.** Replace each true factor in the level derivative sum by $U_4$. For every $n\ge1$, take the actual ordered recursion on $B_{n+4}(0)$, under any choice of neighbor order, including choices adapted to the whole history. Even restricting to paths that take only positive coordinate steps gives
$$
\sum_{\substack{|v|=n\\\text{positive steps}}}\ \prod_{u\prec v} U_4(G_u,u)
> 1.23\,(1.0738)^{n-1}.
$$
The product uses the strict ancestors. The same bound holds for $U_2$. Thus increasing block length cannot repair this choice of factors. This is an obstruction on **actual** recursion paths to the use of these particular upper bounds. It does not establish growth for the products of the true marginals.

## Three children suffice

For every occurrence reached along a positive geodesic, all three next positive coordinate moves are present. No earlier center is adjacent to one of those future sites. None can have been deleted by an earlier center. Balls used below lie inside the original ball.

Fix a positive geodesic ending at a parent and consider its three positive children in their relative order. For each child recenter it at the origin. Let $x_j$ be the center $j$ steps back from the child, so $\|x_j\|_1=j$. In the radius-$r$ ball of the child make these deletions.

1. Remove every $x_j$ with $1\le j\le r$ that exists on the path.
2. For every odd $j\le r+1$ on the path remove all neighbors of $x_j$ in the ball, except the child itself and, when $j=1$, its **later** positive siblings. They are known to remain present.

Every deleted center in step 1 is absent in the real recursion. Step 2 deletes a superset of all other possible missing **even** sites. Only an odd past center can have removed one, and centers farther than $r+1$ cannot affect the ball. A later positive sibling is untouched by older steps since it is a geodesic continuation. Uncertain missing **odd** sites are restored. Consequently the computed marginal is a lower bound for the truncated child marginal for any interleaving with the other directions.

The comparison depends only on the previous $r$ directions of the parent path and the relative order of the three positive moves. Short histories use just the existing directions. [The exact enumeration](geodesic.cpp) tests every history and all six relative orders. For each order sum the three lower bounds. Only then minimize over orders and histories. The results, rounded down, are

| Child depth | Parent histories for $r=4$ | Lower bound for the sum |
|---|---:|---:|
| 1 | 1 | 1.15957 |
| 2 | 3 | 1.15957 |
| 3 | 9 | 1.09132 |
| 4 | 27 | 1.09132 |
| 5 and later | 81 | 1.07380 |

At child depths five and later only the last four parent directions matter. At $r=2$ the worst sum exceeds 1.27224. The [integer record](geodesic.log) gives the exact rational minima.

## From the local calculation to arbitrarily long paths

Write $W_k$ for the sum of the products along positive paths of length $k$, **including** the endpoint factor. The previous estimate gives $W_{k+1}>1.0738 W_k$ whenever the next layer is needed. Every depth-$n$ product without its last factor occurs three times for its depth-$(n-1)$ prefix. Thus the claimed sum equals $3W_{n-1}$. Both full-ball root marginals satisfy $3U_r>1.23$.

The conclusion survives any weights on the occurrences with common bounds $0<m\le h\le M<\infty$, since telescoping costs at most the factor $m/M$ in the lower bound. Allowing the initial root a bounded loss or deleting finitely many initial levels does not change the growth. It also applies to **every universal upper bound based only on the current four-shell mask**. Such a bound must be at least $U_4$ by taking the observed mask as the whole graph. This last argument would not justify the same claim for an upper bound using additional exterior or path information.

In particular the [finite even-radius test](response.md#why-even-radii-can-eventually-suffice) cannot work at radius two or four, whatever positive geometry weights and orders are selected. Radius six is its first remaining candidate. The proof does not exclude contraction at shorter radii when true occupation probabilities replace the upper bounds.

## The same paths contract with the true factors

For any order keep at most three children at each occurrence for purposes of the sum, leaving the underlying region unchanged. Write $p$ for the true probability at the parent and $p_j$ for the selected child probabilities. For $d$ selected children, $1\le d\le3$, the odds satisfy $p/(1-p)\le\prod_{j=1}^d(1-p_j)$ since every unused vacancy factor is at most one. Consequently

$$
\left(p\sum_{j=1}^d\sqrt{p_j}/\sqrt p\right)^2
\le d^2p\left(1-(p/(1-p))^{1/d}\right)
\le 3\,(0.2299808)<0.831^2.
$$

The first inequality uses Cauchy–Schwarz and AM–GM. The last bound follows from the [rational cap test](../aggregate/README.md#seven-weights-control-the-whole-tube) for $d=1,2,3$. The empty sum is zero. Since $1/65\le p\le1/2$, iteration bounds the unweighted sum of strict-ancestor products by $\sqrt{65/2}\,(0.831)^n$. This includes the very same positive paths on which the four-shell factors give exponential growth. The argument for four selected children gives $4(0.2403682)<0.981^2$ in the squared estimate.

## Reproduce

From this directory run

~~~sh
bash replay.sh
~~~

Keep assertions enabled. The script uses GNU C++17 and GMP. It checks the two reused transfer sources by digest. One counts independent sets by processing the even sublattice and summing over odd sites as their neighborhoods close. The other processes the odd sublattice first and computes the two root branches separately. The latter uses coordinate permutation symmetry for caching and checks equality of the exact rational marginals on all masks. There are 433 radius-four masks including the full ball, with 79 representatives in the second calculation. The two methods share the geometric enumeration. No floating-point comparisons enter the acceptance test.

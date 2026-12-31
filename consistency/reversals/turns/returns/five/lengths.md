# Exponential tails for full runs at zero score

Consider a [stationary physical path](../../../../physical/stationary.md) of score zero at unit activity. Let $U_m$ be the per-step frequency of a nonfull vertex followed by at least $m$ full vertices. Thus $S=U_2$ is the start frequency. Sample a start and let $L$ be the full length of its maximal run, including the first two full vertices. Put $R=0.79836$ as in the [four-symbol bound](suffix.md).

**Theorem.** For every integer $k\ge3$,
$$
 S\Pr(L\ge k+1\mid\text{start})=U_{k+1}
 \ \le\ \frac{\log(1+27 R^{k/3})}{\log 8}.
$$
In particular, $\mathbb E[b^L\mid\text{start}]<\infty$ for every $1<b<R^{-1/3}$, including $b=1.077$. The [start bound](pressure.md) $S>0.0288$ gives
$$
 \Pr(L\ge301\mid\text{start})<1/12000000.
$$
The start-sampled mean is **less than 5.98**. The proof makes no independence assumption on different runs.

## Summing arbitrary gaps by destination

Let $D_j(x)$ be the ordinary mass of all $j$-edge paths from occurrence $x$, including $D_0=1$. For $0<z<1$,
$$
 \sum_{j\ge0}z^jD_j(x)\le B(z):=\frac{33}{2}\left(\frac{1+z}{1-z}\right)^3. \tag{1}
$$
To see this on a finite physical tree, group paths by their terminal **lattice site**, over all lengths. By the [derivative identity](../../../../physical/response.md#a-derivative-with-no-cancellation), the sum of their masses multiplied by their terminal occupations is $|\operatorname{Cov}(X_v,X_w)|/(1-p_v)$ for source $v$ and terminal site $w$. Bipartiteness gives the same sign at every length. This quantity is at most $1/2$ by Cauchy–Schwarz and $p_v\le1/2$. Every nonroot terminal occupation is at least $1/33$. Also $j\ge\|v-w\|_1$. Summing $z^{\|v-w\|_1}$ on $\mathbb Z^3$ gives (1). Truncation and then monotone convergence give the same estimate on limiting trees.

The [uninterrupted-run bound](suffix.md) shows that the ordinary mass of all $k$-edge paths with all $k+1$ vertices full is at most $21R^k$. Indeed the ratio of maximum to minimum height is at most $5\sqrt{33/2}<21$. The plain mass bound extends to limits at every fixed $k$.

## Counting disjoint segments

For an $n$-edge path $\xi$ let $J$ count indices $1\le t\le n-k$ with a nonfull vertex at $t-1$ followed by full vertices from $t$ through $t+k$. Each such index selects $k$ full edges, and the selected segments are disjoint. Expand $8^J=(1+7)^J$ by marking an arbitrary subset of them. A term with $r$ marks has $r$ segments and $r+1$ gaps. Enlarge the sum by allowing arbitrary paths between marked segments and dropping the nonfull predecessor requirement on those segments. With $w(\xi)$ the ordinary mass, (1) gives
$$
 \sum_{n\ge0}z^n\sum_{|\xi|=n}w(\xi)8^J
 \ \le\ B(z)\sum_{r\ge0}\left[7\cdot21(Rz)^k B(z)\right]^r. \tag{2}
$$
The gap lengths are summed at the occurrence where each gap starts. This uses the uniform bound on the whole discounted sum in (1).

Choose $z=(1+27R^{k/3})^{-1}$. Then $1-z=27R^{k/3}z$, so the ratio in (2) is at most $7\cdot21\cdot132 z^{k-3}/27^3<1$. Thus the weighted mass at level $n$ is at most $C_k z^{-n}$ uniformly in the initial tree.

Apply log-sum to the stationary path conditional on the initial tree. As in the [pressure argument](pressure.md#the-path-estimate-behind-1), the mean conditional entropy is at least the accumulated mean action entropy. For $n\ge k$ this gives
$$
 n\sigma+(n-k)U_{k+1}\log 8\le\log C_k-n\log z .
$$
Set $\sigma=0$ and let $n$ increase. This proves the tail bound. The moment assertion follows from $\log(1+x)\le x$ and a geometric series. For the stated numerical tail use $k=300$ and $\log 8>2$, the latter by strict convexity of $1/x$ on $[1,2]$.

## The mean and the last pressure row

Let $P_m$ denote the probability that $m$ consecutive vertices are full. Stationarity gives $U_m=P_m-P_{m+1}$. In particular $P_2=S+C$ and $P_3=C$ for continuation frequency $C$. In fact $P_m\to0$. On paths of $n$ edges multiply the ordinary mass by $R^{-n}$ when all vertices are full and by one otherwise. The level sum is at most $21+(33/2)(2n+1)^3$ by the same destination argument. Log-sum at score zero gives
$$
 nP_{n+1}\log(1/R)\le\log\left(21+(33/2)(2n+1)^3\right).
$$
Consequently $\sum_{m\ge3}U_m=C$, and the conditional mean equals $2+C/S$.

The [pressure inequalities](pressure.md) give $S+C<1/2$ and
$$
 0.9999\ge 0.709^{S}\,1.09^C .
$$
The last row actually charges a subset of starts, so enlarging its exponent to $S$ decreases the right side. If $C\ge(199/50)S$, then $S<25/249$ and $0.9999\ge (0.709\cdot1.09^{199/50})^S$. This requires the base to be below one and implies $0.9999^{498}>0.709^{50}1.09^{199}$, contrary to the exact comparison. This proves the mean bound.

Run `python3 -IB lengths.py` to check the [scalar comparisons](lengths.log).

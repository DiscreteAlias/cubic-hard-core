# An entropy bound when the later arm has little response

Work at unit activity with the [signed critical lift](../../../joint/flow.md), or normalized response to one distant perturbation. Consider any of the [34 exceptional geometries](../signed/five.md). The one-exit arm $i$ leads to $x$, shared with the later arm $k$. Let $m$ be the intervening arm, $u$ its corner shared with $k$, and $n$ the remaining arm. The order is $i,m,k,n$ or $n,i,m,k$.

Write $a_j$ for the signed action on arm $j$, $F_{jy}$ for the conditional two-step law given the source state, $p_v$ for the source occupation and $p_j$ for the occupation in the ordered child graph. Thus $\sum_y F_{jy}=a_j$, $\sum_j a_j=1$ and $F_{ix}=a_i$. Use natural logarithms.

**Theorem.** If $a_k\le a_i/100$, including $a_k=0$, then
$$
\begin{aligned}
 H(F)+a_i\log40 &\le \log(27/5),\\
 \log p_v+H(F)+\sum_j a_j\log p_j+a_i\log40
 &<\log(9/25).
\end{aligned}
$$
The second inequality concerns the score of two local steps. The first gives a deficit of at least $\log(5/3)+a_i\log40$ from the entropy of the uniform distribution on nine paths. Neither inequality forbids a local cutoff.

## A weighted sum over paths

Use positive weights

| Path | $w_{jy}$ |
|---|---:|
| $i,x$ | $2/7$ |
| $m,y$ with $y\ne u$ | $3/2$ |
| $m,u$ or any path through $k$ | $1/64$ |
| Any path through $n$ | $1$ |

The [intervening-arm bound](../signed/intervening.md) gives $a_m\ge C(a_i-c a_k)$. In the graph $K$ just before $k$ let $z$ be the probability all exits of $m$ are vacant and $g_u$ the absolute occupation derivative at $u$ with the source normalization. The [vacancy comparison (4)](../response.md#the-common-conditional-graph) at $m$ yields $F_{mu}\le g_u/(1+z)$ since $p_m=z/(1+z)$. Apply the same edge argument as for $x$ in the intervening-arm bound, now at $u$ adjacent to $k$. With $D=2^{d_k-1}$ it gives $g_u\le (D+D/(2D+1))a_k$. Use $z\ge 2^{-d_m}$. This proves $F_{mu}\le\eta a_k$ and, under the hypothesis, $a_m\ge A a_i$ for the following choices.

| $(d_k,d_m)$ | $c$ | $C$ | $\eta$ | $A$ |
|---|---:|---:|---:|---:|
| $(3,3)$ | $320/63$ | $27/2$ | 4 | $64/5$ |
| $(3,2)$ | $32/7$ | 26 | 4 | 23 |
| $(4,2)$ | $576/65$ | 26 | 7 | 23 |

In each row $(2/7)^{100}(3/2)^{100A-\eta}\ge40^{100}64^{\eta+1}$. Hence
$$
\sum_{jy}F_{jy}\log w_{jy}
=a_i\log(2/7)+(a_m-F_{mu})\log(3/2)-(a_k+F_{mu})\log64
\ge a_i\log40 .
$$
For arbitrary positive terminal values $U_{jy}$ the log-sum inequality gives
$$
\log p_v+H(F)+\sum_{jy}F_{jy}\log(p_j U_{jy})+a_i\log40
\le\log\left(p_v\sum_{jy}w_{jy}p_j U_{jy}\right). \tag{1}
$$
Omitting the occupation and terminal factors gives the entropy assertion since $\sum w_{jy}\le27/5$. For the local score set every $U_{jy}=1$ and use the following joint calculation.

## One exterior for all prefixes

Expose the exterior of the center, its four arms and the five visible sites. Only those five sites have exterior edges. They are mutually nonadjacent. Group exterior weights $r_U\ge0$ by the set $U$ of sites unblocked by the exterior. The same 32 numbers apply in every prefix with the center vacant. For instance, with all arms vacant, any specified occupied subset $S$ of the five sites and the rest vacant has weight $\sum_{U\supseteq S}r_U$. The weights can be normalized by any common positive factor. This representation passes to limits.

Number the arms from 0 through 3 in order. For $0\le j\le4$, let $Z_j$ be the partition sum with center and first $j$ arms vacant. Writing $N_l$ for the exits of arm $l$, one has
$$
Z_j=\sum_U r_U\sum_{B\subseteq\{j,\ldots,3\}}2^{|U\setminus\bigcup_{l\in B} N_l|},
\qquad
p_j=1-Z_{j+1}/Z_j\ (j<4),\quad p_v=Z_4/(Z_0+Z_4).
$$
Indeed choosing the center occupied forces all four arms vacant. In a finite remote perturbation the signed increments are also given by differentiating $\log(Z_{j+1}/Z_j)$ with the same normalization. We use the response comparisons above, without assuming that arbitrary signed exterior weights can arise.

Let $W_j=\sum_{y\in N_j}w_{jy}$. Starting with $P_0=9\cdot448(Z_0+Z_4)$ and $B_0=Z_4$, form
$$
P_{j+1}=Z_j P_j-25\cdot448 W_j(Z_j-Z_{j+1})B_j,\qquad
B_{j+1}=Z_j B_j.
$$
Then $P_4/B_4=448(9/p_v-25\sum W_j p_j)$. Every coefficient of the homogeneous quintic $P_4$ is strictly positive. This proves $p_v\sum W_jp_j<9/25$ for **all** nonzero nonnegative exterior mixtures.

| Ordered degrees | Count | Smallest coefficient |
|---|---:|---:|
| $(2,1,3,3)$ | 14 | 39,520,256 |
| $(3,1,2,3)$ | 10 | 42,387,456 |
| $(2,1,2,4)$ | 6 | 48,032,256 |
| $(1,3,3,2)$ | 4 | 39,520,256 |

The [checker](entropy.py) groups geometries by all five contact masks in arm order and by the four weights $W_j$. It iterates through all $\binom{36}{5}=376992$ monomials per group, taking each distinct variable in a monomial once as the possible linear factor. Thus repeated variables carry the usual polynomial coefficients. The computation uses integers and rational numbers only. To reproduce the [output](entropy.log) from the repository root, run

~~~sh
python3 -IB consistency/reversals/turns/shell/entropy.py
~~~

## A wider range of signed responses

For the same 34 geometries let $\ell(F)=\sum F_{jy}\log w_{jy}$. The earlier comparison gives the following lower bound for every response, including when $a_k>a_i/100$.
$$
\ell(F)\ \ge\
a_i[\log(2/7)+C\log(3/2)]
-a_k[(Cc+\eta)\log(3/2)+(\eta+1)\log64].
$$
Thus $\ell(F)\ge a_i\log(33/32)$ whenever $a_k\le a_i/K$ for the $K$ below.

| $(d_k,d_m)$ | Geometries | $K$ |
|---|---:|---:|
| $(3,3)$ | 18 | 12 |
| $(3,2)$ | 10 | 8 |
| $(4,2)$ | 6 | 14 |

Indeed, set $t=C(1-c/K)-\eta/K$. Raising both sides of $(2/7)(3/2)^t\ge(33/32)64^{(\eta+1)/K}$ to the product of $K$ with the denominator of $t$ gives the [integer checks](entropy.py). The entropy and score bounds above therefore hold in this wider range with $\log(33/32)$ in place of $\log40$. The larger bonus $\log40$ remains available at $a_k\le a_i/100$.

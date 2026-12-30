# One-exit turns at the first possible shell size

Use the [continued-square event with nine or more two-step paths](../paths/README.md) at unit activity. Suppose exactly five distinct sites are visible and the chosen turning arm $i$ has just one exit $x$. Denote by $k$ the other arm sharing $x$. Count a geometry by the incoming symbol, missing arm, visible set and chosen arm in the source frame, using the [physical histories](../geometry/README.md#exactly-which-turns-are-possible).

**There are 366 labeled geometries.** For 332 of them the [signed critical responses](../../../joint/flow.md) satisfy $a_k\ge a_i/128$. This also holds for a single distant staggered perturbation. In each remaining geometry we construct a limit of the latter type with $a_k=0$ and $a_i=F_{ix}>0$. We do not know whether any of the 34 cutoffs occurs in a stationary equality law.

| Position of $k$ in the child order | Count | Conclusion |
|---|---:|---|
| Earlier than $i$ | 262 | $a_k\ge 17a_i/642$ |
| Immediately after $i$ | 63 | $a_k\ge149a_i/2176$ |
| Later, with all intervening exits still touching retained arms | 7 | $a_k\ge a_i/128$ |
| Later, with an intervening exit touching no retained arm | 34 | A remote perturbation can give $a_k=0$ |

An arm is retained if it is $k$ or comes after $k$. The first two lines follow from the [ordered pair comparisons](../response.md) since $i$ has only one exit. Here we need no local source term on $i$, as holds in the critical limit and for the remote response. These are uniform lower estimates, with no optimality claim.

## Why the geometry simplifies

Each visible site accounts for one or two paths. Five sites and at least nine paths require at least four shared sites. Only $x$ can involve $i$, and each pair of other arms has at most one common corner. So there are exactly nine paths, consisting of four shared sites and one single-contact site. The other three arms have all three pairwise corners. They point along three mutually perpendicular axes. The single-contact site is on one of these three arms. This leaves degree patterns $(1,2,2,4)$ and $(1,2,3,3)$.

The [enumeration](five.py) checks the [maximal source masks](../geometry/verify.py), takes five-site subsets with duplicates removed for each incoming symbol and hole, and applies the preceding tests. The four incoming symbols give 80, 94, 96 and 96 choices respectively. The two degree patterns give 108 and 258. For the last two lines of the table, test whether some intervening arm has an exit $r$ with no incident retained arm.

## Seven cases with a retained connection

With intervening arms but no such $r$, the order must be $i,m,k,n$. Indeed if $k$ were last, the corner between the two arms different from $i,k$ would give such an exit. The exits of $m$ are precisely the two shared sites $u$ with $k$ and $t$ with $n$. Write $b$ for the corner between $k,n$. We have $(d_k,d_n)=(3,3)$ or $(4,2)$.

Work in the conditional graph $K$ just before choosing $k$, with $v,i,m$ vacant. Use the [same normalization](../response.md#conditioning-a-response) on all derivatives. Put $g_w=|\dot p_w|$, $R_w=g_w/(1-p_w)$ and $r_w=p_w/(1-p_w)$ in $K$. Then $a_k=R_k$. For adjacent $w,y$ in $K$, differentiate $p_w=(1-p_y)p_w^{K-y}$. Both terms have the sign of the response at $w$, by conditional monotonicity and opposite parity. Consequently
$$
R_w\ge r_w R_y,\qquad r_w\ge 2^{-\deg_K(w)}.
$$
The odds equal the probability all neighbors are vacant after deletion of $w$, which gives the last inequality by successive vacancy conditioning. We use these comparisons on the edges $kx,ku$ and the path $k,b,n,t$.

### Joint odds on the three vertices

Put $\alpha=p_k^{K-b}$, $\beta=p_n^{K-b}$, and $h=r_b$. Then $p_k=\alpha/(1+h)$ and $p_n=\beta/(1+h)$. By the two possible degrees,
$$
\alpha\ge\frac1{1+2^{d_k-1}},\qquad
\beta\ge\frac1{1+2^{d_n-1}},\qquad
\alpha+\beta\ge2/5,\qquad \alpha\beta\ge1/27.
$$
Conditional association of vacancies among the neighbors of $b$ gives $h\ge(1-\alpha)(1-\beta)/16$, using at most four other neighbors. Let $A=(1-\alpha)(1-\beta)$. The convex function $A/h+h$ is at most $16+1/16$ on $[A/16,1]$ by evaluation at the ends. Thus
$$
\frac{1}{r_k r_b r_n}
=\frac{A/h+h+2-\alpha-\beta}{\alpha\beta}
\le 27(16+1/16+2-2/5)=B.
$$
The sites $x,u,t$ each miss at least one neighbor in $K$, so $1-p_w\le32/33$ there. The edge and path comparisons yield
$$
g_x,g_u\le (32/33)16 a_k,\qquad g_t\le (32/33)B a_k. \tag{1}
$$

### Reinstating the intervening arm

Let $H=K+m$. Reinstating $m$ multiplies the weights on $K$ by $W=1+\mathbf1_{\{u,t\text{ vacant}\}}$. The factor has zero explicit activity derivative in the remote problem, and the same identity holds for signed masses by the critical flip equations. Since $W+\eta_u+\eta_t$ is increasing in the positive occupation bits,
$$
a_m=-\partial\log\mathbb E_K W\le\frac45(g_u+g_t),
$$
where $\mathbb E_K W\ge5/4$ by successive vacancy conditioning.

Write $q=p_x^H=p_x\mathbb E_K(W\mid x=1)/\mathbb E_K W$. The conditional expectation is at most the unconditional one by association and has nonpositive derivative by conditional monotonicity. Thus $\dot q\le g_x+q a_m$. Also $q\le8/17$ since the odds at $x$ are at most the vacancy probability of $k$ in $H-x$, where $k$ has at most three neighbors. Reinstating $i$ now gives vacancy probability $1/(2-q)$ at $i$. By (1),
$$
a_i=\frac{\dot q}{2-q}
\le \frac{32}{33}\left[\frac{17}{26}\,16+\frac{16}{65}(16+B)\right]a_k
\le 128 a_k.
$$
All conditionings are performed before taking normalized limits. As in the [two-site comparison](named.md), the monotonicity statements hold after pins and the conditional denominators have positive lower bounds.

## Thirty-four induced cutoffs

Here an exit $r$ touches some intervening arm $m$ and no retained arm. The program constructs a graph on the center, four arms and five visible sites, plus two rays. For $r$ it tries the ray $r+j m$, identifying an arm with its unit vector. For $x$ it tries $x+j d$ for each arm $d$ incident to $x$. Take $j=1,2,\ldots$ with arbitrary finite truncations. Require that each ray touch the core only at its base and that the rays be disjoint and nonadjacent to one another. The program also finds a four-step incoming history starting with incoming symbol zero, extendible by a straight approach, whose deletions miss the graph. These tests succeed in each of the 34 cases.

Here are details ensuring finite checks suffice. Both rays increase their ambient norm by one per step. Two points on different rays can be equal or adjacent only at indices differing by at most one. For directions on distinct axes, comparing the coordinate in the first direction bounds the first index by five, since the two bases have norm two. Opposite directions give the same bound on the sum. For parallel rays with the same direction, subtract a common number of steps to test the same difference at the start. The four-step history has positions of norm at most four with deletions of norm at most five. Its initial straight extension starts at a point of norm at most four. A meeting with an outgoing ray would occur within the first six steps on both, or reduce by parallel translation to one with an index zero, already tested. The program uses ten steps. Earlier straight steps go first and remove only sites on that approach.

Perturb the tip of the ray from $r$ with staggered sign. When $k$ is reached, all arms touching $r$ are gone. Its ray and base are disconnected from $k$, giving $a_k=0$. Just before $i$, however, a path from $i$ to $r$ still runs via $x,k$, the corner of $k$ with $m$, and $m$. The latter corner exists by the three pairwise contacts. Both ordered routes through $x$ retain its own ray.

For strict positivity in the limit, integrate out each truncated ray. Its base gets effective activity obtained by iterating $s\mapsto1/(1+s)$ from one. The perturbation changes the activity at $r$ with positive speed since $r$ has even parity. This speed cancels from the normalized derivative. The two base activities lie in $[1/2,1]$ and converge to $(\sqrt5-1)/2$. In the finite remaining graph the derivative at $r$ with respect to its own log activity is a positive variance. The adjacent-site derivative comparison above propagates positivity along the indicated path to $i$ and, in the full graph, to the center. All required finite probabilities and conditional derivatives are continuous with positive denominators at the limiting activities. Thus $F_{ix}=a_i>0$ also in the limit. This generalizes the [explicit five-site construction](threshold.md) to every case in the last line of the table.

Run `python3 -IB consistency/reversals/turns/signed/five.py` from the repository root for the [counts, geometry checks and rational comparison](five.py). See the [recorded output](five.log).

An [independent reconstruction](review/README.md) gives the same complete list with just two incoming steps, checks the rays at all lengths by exact minimum distances, and computes the response polynomials for all 34 cutoffs.

In all 34 cases there is a [specific intervening arm](intervening.md). It carries at least $a_i/174$ unconditionally in the signed setting. If $a_k=0$ it carries at least $27a_i/2$.

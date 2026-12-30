# How much response must compete with a square route?

Use the [joint critical limits](../../joint/flow.md) at activity one. The estimates below hold for the optimizer constructed there if mixing fails. They use conditional association of the approximating derivatives. We make no assumption that an arbitrary optimizer on unmarked trees carries these derivatives.

At a four-child source $v$ number the children **by position in the prescribed order**. Suppose $i<k$ and these two neighbors share another neighbor $x$ besides $v$. Write $a_j$ for the signed action at the source and $F_{jx}=a_j a_{jx}$ for the probability of the ordered path through $j$ to $x$, zero when $a_j=0$.

**Theorem.** A late route forces an earlier branch. An early route forces mass between it and the late branch, including the late branch itself in the sum.
$$
a_i\ge \frac{17}{642}F_{kx},
\qquad
\sum_{i<j\le k}a_j\ge\frac{149}{2176}F_{ix}
\quad\text{if child }i\text{ has at most three exits}.
\tag{1}
$$
Only the second inequality needs the exit restriction. The exact comparisons below also apply when neither exit count is small. They use the odds on one common graph and allow the two paths to impose different earlier vacancies.

Let $z$ be the conditional probability at a source of the [turning jump followed by a shared corner](README.md), including the two sampled steps. It is zero outside the prescribed source class. The aggregate consequence is
$$
1-\max_j a_j\ \ge\ \frac{17}{659}\,z.
\tag{2}
$$
In particular, in the signed stationary equality construction the expected mass outside the most likely branch, **counting only states with $z>0$**, exceeds $1/238300$. This uses the [frequency bound](README.md) $\mathbb E z>1/6147$. The bound is weighted by the probability of visiting the state. It does not give a uniform positive lower bound on $z$ at every such visit.

## Conditioning a response

Keep one normalization throughout a comparison. In a finite parent graph increase log activities on the sublattice of $v$ and decrease them on the other, at unit speeds. Divide all derivatives by the positive parent log-odds response $C(v)$. For any vacancy-deleted graph $U$ write
$$
p_w^U=P_U(w=1),\qquad g_w^U=|\dot p_w^U|,\qquad R_w^U=g_w^U/(1-p_w^U).
$$
The dot includes the common normalization. Equivalently $R$ is the absolute derivative of log vacancy. The sign of $\dot p$ is fixed by parity.

For any extra set $D$ of sites to vacate, away from $x$,
$$
g_x^U\ge P_U(D\text{ vacant})\, g_x^{U-D}. \tag{3}
$$
Indeed use the occupation bit on the parent sublattice and the vacancy bit on the other. Up to normalization $g_x$ is the covariance of the transformed bit with the sum of all transformed bits. Condition on one bit. Both within-branch covariances are nonnegative. The two conditional means of each increasing observable are ordered in the same direction, by its nonnegative covariance with the conditioning bit. Thus the between-branch term is nonnegative too. Keep just the vacancy term and repeat. This uses [association after pinning](../../joint/flow.md#compactness-of-local-responses). The same proof works for nonnegative weights on the transformed bits.

At finite size use $a_j=R_j$ in its ordered child graph, keeping the original normalization. A length-two mass is the product of the two response increments with the appropriate child normalization, equivalently the first child probability times $R_x$ in the twice-deleted graph with original normalization. These facts follow by differentiating the ordered vacancy product. In finite volume there is a source term, so the increments at the parent sum to $1-1/C(v)$. An individual child has exit masses summing to at most its incoming mass. Reordering a consecutive block of siblings preserves its total increments by the product rule for their conditional vacancies.

All comparisons pass to joint critical limits. Each probability and normalized conditional derivative here uses bounded-radius cylinders, with conditioning denominators bounded below by products of $1/2$ for vacancies. The product formula for a two-step mass also holds on a branch of vanishing flow since the mass is bounded by its first increment. In the critical limit the source term vanishes. No infinite signed measure is needed.

## The common conditional graph

Vacate $v$ and all siblings preceding $i$ to get $H$. Put $G=H-i$, let $B$ be the intervening siblings $i<j<k$, and put $K=G-B$. In graph names a child denotes its site. Write
$$
p=p_i^H,\qquad q=p_x^G,\qquad r=p_k^G,\qquad
\beta=P_G(B\text{ vacant}).
$$
Here $\beta$ is a vacancy probability, unrelated to the numerical walk penalty. Set $N=N_H(i)$, the exits of $i$. If $A$ is the prefix before $x$ among these exits, put
$u=P_G(A\cup\{x\}\text{ vacant})$. By (3),
$$
F_{ix}=p R_x^{G-A},\qquad
g_x^G\ge \frac{u}{p}F_{ix}\ge\frac{F_{ix}}{1-p}.
\tag{4}
$$
Indeed $u\ge P_G(N\text{ vacant})=p/(1-p)$. In the late branch the same calculation in $K$ gives
$(1-p_k^K)g_x^{K-k}\ge F_{kx}$. Since $k,x$ are adjacent, differentiating $p_x^K=(1-p_k^K)p_x^{K-k}$ gives
$$
g_x^G\ \ge\ \beta g_x^K
=\beta\left((1-p_k^K)g_x^{K-k}+p_x^K a_k\right)
\ \ge\ \beta(1+q) F_{kx}. \tag{5}
$$
Vacating $B$ can only increase the occupation of $x$ by staggered association, and $a_k\ge F_{kx}$.

Putting $x$ first at $i$, and moving $k$ to just after $i$ in the parent order, respectively, gives
$$
a_i\ge p R_x^G,\qquad
\sum_{i<j\le k}a_j\ge R_k^G\ge\frac{r}{1-r}R_x^G.
\tag{6}
$$
The last bound follows by differentiating $r=(1-q)p_k^{G-x}$, with the two contributions having the same sign. The move of $k$ preserves the whole block sum. It need not preserve $a_k$. Equations (4)–(6) compare the two paths using the same $g_x^G$, even if $A$ or $B$ is nonempty.

## Uniform constants

For the early route condition $k$ on $x$ vacant in $G$. At most four neighbors remain, since $v$ was removed. Thus $r/(1-q)\ge1/17$. Also $q\le(1-r)/2$, so $q\le16/33$. From (6),
$$
\sum_{i<j\le k}a_j\ \ge\ \frac{g_x^G}{16+q}.
$$
When $|N|\le3$, $p/(1-p)\ge(1-q)/4$. Using (4), the coefficient on $F_{ix}$ is at least $(1+(1-q)/4)/(16+q)$, minimized at $q=16/33$ with value $149/2176$.

For the late route put $w=P_G(N\setminus\{x\}\text{ vacant}\mid x=0)$. Thus
$$
\frac{1-q}{p\beta}=\frac1{\beta w}+\frac{1-q}{\beta}.
$$
There are at most two intervening sites and four additional exits in $N$, so $\beta\ge1/4$ and $w\ge1/16$. Except when $|B|=2$ and $|N|=5$, at least one of these bounds doubles. The displayed expression is then at most $32+4(1-q)\le39-3q$.

In the remaining case some $b\in B$ is perpendicular to the direction to $i$, as at most one sibling is opposite. The diagonal $y$ of that square belongs to $N\setminus\{x\}$ because $i$ has five exits. Write $u_0=P_G(b=0)$ and $v_0=P_G(y=0)$. Then $\beta\ge u_0/2$ and $w\ge v_0/8$ by the vacancy lower bound and association of the vacancies at $x,y$. Adjacency gives $2u_0+v_0\ge2$ and $u_0+2v_0\ge2$ by conditioning either site on the other vacant. Both coordinates are in $[1/2,1]$. Consequently
$$
\frac{1-q}{p\beta}\le\frac{16}{u_0v_0}+\frac{2(1-q)}{u_0}\le39-3q .
$$
The middle expression is convex on positive coordinates (differentiate twice). Its largest value on the polygon occurs at a vertex. Substitution at $(1/2,1),(1,1/2),(1,1),(2/3,2/3)$ gives the last inequality. Since $x$ has at most five neighbors after deleting $i$, $q\ge1/33$. Equations (5) and (6) now give $a_i\ge (1+q)F_{kx}/(39-3q)\ge17 F_{kx}/642$.

## Summing at one source

For any first choice $i$ let $z_i$ be its joint mass with the event, so $z=\sum_i z_i$. For corners shared with an earlier sibling, (1) charges each term to a distinct earlier sibling. Their sum is at most $(642/17)\sum_{j<i}a_j$.

For corners shared with later siblings use (4) before dropping the prefix. Let $d\le3$ count the exits of $i$, let $u_h$ be the probability under $G$ that its first $h$ exits are vacant, and put $w_h=u_h/u_{h-1}$. Thus $p=u_d/(1+u_d)$ and $1/2\le w_h\le1$. From (4) and (6) the sum charged to later siblings is bounded by
$$
\frac{33}{2}\left(\sum_{h=1}^d\frac{p}{u_h}\right)\sum_{j>i}a_j .
$$
The parenthesis is at most two. For $d\le2$ each term is at most one. For $d=3$ it equals
$$
\frac{1+w_3+w_2w_3}{1+w_1w_2w_3}\le2
$$
by $w_3\le1$ and $2w_1\ge1$. Each exit gives at most one square. Thus
$z_i\le(642/17)\sum_{j<i}a_j+33\sum_{j>i}a_j\le(642/17)(1-a_i)$.
The same conclusion is immediate if this child cannot realize the event. Add $z-z_i\le1-a_i$ and choose a largest branch to obtain (2).

## Why the interval of competitors matters

A response to a single distant site can have $F_{ix}>0$ and $a_k=0$ even though **both** routes through $x$ can continue indefinitely. The following example concerns the local conditional inequalities. It is neither a stationary example nor a claim of a diverging sum of responses.

Use incoming symbol 2 at the origin and omit $Y$, so the four children in order are $i=-Y,m=X,k=-Z,Z$. Put $x=-Y-Z$. Keep the induced graph on these five star sites and $x,X-Z,X+x$. Attach straight rays $m+nX$ and $x-nY$ for $n\ge1$. The previous path comes from $-X-nY$ to $-X$ and then to zero, turning by symbol 2. Its earlier deletions miss all retained sites. Both routes to $x$ can take the second ray. The branch at $i$ has just the one exit $x$.

Truncate the rays at arbitrary positive lengths. Vary log activity only at the far end of the first ray with the staggered sign. Let $r,s$ be the detached odds at the first sites of the two rays, respectively. The variation changes $r$ at nonzero speed and leaves $s$ fixed. Vacant and occupied source weights, after dividing out the two detached vacant weights, are
$$
T=42+24r+36s+20rs,\qquad (1+r)(5+3s).
$$
The joint weight for the source and $i$ vacant is $24+14r+18s+10rs$. Dividing the derivative of the ordered log vacancy by that of the root log odds gives
$$
F_{ix}=a_i=\frac{12(1+r)(1+s)}
{(24+14r+18s+10rs)(18+16s)}>0.
$$
The site $m$ is deleted before $k$, disconnecting the perturbation. Thus $a_k=0$, and $a_m=1-a_i$. This persists as both lengths tend to infinity, since $r,s\to(\sqrt5-1)/2$. For the purpose of these local comparisons there is no need to differentiate an infinite Gibbs state. These are limits of normalized finite responses. The driving term at the remote site is different from the all-site field used to construct a stationary optimizer. This example rules out replacing the interval by $a_k$ based on a common response to arbitrary nonnegative transformed fields alone.

## Verification

Run `python3 -IB response.py` from this directory. The [finite check](response.py) enumerates the independent-set counts and first derivatives by vertex deletion. It covers all 128 induced subsets containing the specified four-child star in a $3\times2\times2$ box and 20 further cases realizing all five potential exits at one child. For each graph it tests every parent order and every pair of earlier vacancy sets on the two arms of each square. To cover all pairs it checks the maxima over each prefix separately in the inequalities for that arm. It also checks the remote-site example at seven lengths by a separate covariance calculation. See the [recorded output](response.log). The general proof is by conditional covariance and the two shared-odds comparisons.

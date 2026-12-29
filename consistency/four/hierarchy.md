# A strict hierarchy and an aggregate test at unit activity

Use the signed frames and ordered deletions of the [walk recursion](../../mixing/README.md). Consider trees rooted just after a graph edge, with back neighbor absent. A radius-$r$ tree assigns a full $B_r$ mask at every occurrence and copies every bit on each overlap after the prescribed deletions. It takes exactly the moves in the first shell. Unless specified, the seed mask can vary. The usual raw walk tests can be imposed as additional restrictions.

## Every finite radius loses information

**Claim.** For every $r\ge1$ some finite labelled child tree is realizable at radius $r$ and impossible at radius $r+1$, even with the raw walk tests. A fixed infinite labelled child tree with initial previous symbol 0 admitting such masks at every radius is the ordered computation tree of a single possibly infinite induced region.

For the first assertion use the standard seed at the origin, previous symbol 0, and a full ball of radius $r+1$ except for the virtual back site and its predecessor. Let $z=(r,1,0)$. Form the ordinary ordered recursion with one change. In the branch starting along $+x$, remove $z$ as well. Keep it in the branch starting along $+y$. The other branches may use the original graph. Every individual branch is a legal recursion from a graph with the same root neighborhood. The radius-$r$ seed cannot see the change. All later overlaps hold because each branch uses an actual region.

One geodesic takes $r$ steps along $+x$ then a step along $+y$. The other takes one step along $+y$ then $r$ along $+x$. Both have all proper prefixes and no ordered deletion blocks the target. Indeed on a geodesic any later vertex beyond the next one is at distance at least two. The final move is absent on the first route and present on the second. At radius $r+1$ the target stays in every overlap, forcing the same decision. Restricting masks always maps the larger radius into the smaller one. This proves strict inclusion.

For the second assertion, fix a depth $m$. Every query along a path of length at most $m$ lies within $B_m$ of each earlier center on that path. Its availability is therefore determined by the seed mask and the earlier deletions. Consequently the first $m$ levels are exactly the recursion in the induced region specified by that mask, truncated to $B_m$. For a fixed labelled tree admitting masks at arbitrarily large radii, select a subsequence of seed masks eventually constant on each finite ball by diagonal selection. The limiting induced graph gives the prescribed tree through every depth. Conversely an actual graph supplies masks at all radii. This concerns the labelled tree, not uniqueness of the underlying graph.

This proof also shows that through depth $r$ the radius-$r$ relaxation cannot enlarge the set of physical prefixes. It does not establish decay. In particular a different bad tree for each $r$ may have a gap tending to zero.

## A quantitative alternative to looking for a worst path

Consider **physical ordered prefixes** of depth $n$ starting at a nonroot site, for arbitrary induced regions, all incoming frames and previous symbols, with the back site absent. At this local start the previous symbol selects the order. We do not require a history realizing that symbol. This convention closes the family under taking descendant prefixes, and covers every occurrence of the raw-labelled class by the overlap argument. All suprema below are finite-dimensional. A ball of radius $n$ determines a prefix.

Write $\ell=\log 2$. At the depth-$n$ cut give each occurrence an independent message in $[0,\ell]$. Earlier leaves have message $\ell$. Propagate by
$$
t_v=\log(1+\exp(-\sum_j t_j)),\qquad p_v=1-e^{-t_v}.
$$
Let $F_T$ be the resulting root message. Define
$$
a_n=\sup_T\operatorname{osc}F_T,\qquad
B_n=\sup_{T,x}D_n(T,x),\qquad
D_n=\sum_{|v|=n}\prod_{u\prec v}p_u,\qquad B_0=1.
$$
The product is over strict ancestors. A missing level gives zero. The oscillation is exactly the difference in absolute value between the all-zero and all-$\ell$ cuts, since the signs agree. The prefix comes from one region. Independent cut values can be a relaxation of physically attainable exterior messages. In particular $a_n$ is not the extremal induced-ball gap in the radii calculations.

For $n\ge1$ also put $b_n=\sup_T \operatorname{osc} \log p_{\rm root}$. Every internal root has $1/33\le p\le1/2$, so $a_n\le b_n\le 32a_n$ by differentiation. For a sharper comparison, write $\Delta$ for the oscillation of $t$ on an individual prefix. Since $\log p=-t-\sum_j t_j$ at a parent, the opposite monotonicities give
$$
\operatorname{osc}\log p=\sum_j\Delta_j-\Delta_{\rm parent},\qquad
b_n\le5a_{n-1}.
$$
This includes an early leaf by taking the empty sum. Here $a_0=\ell$.

**Block criterion.** The following conditions are equivalent for these physical prefixes.

1. $B_N<1$ for some finite $N$.
2. $B_n,a_n,b_n$ all decay uniformly exponentially.
3. $\limsup_{n\to\infty}n b_n<2$.
4. $\limsup_{n\to\infty}n a_n<2/5$.

Each implies strong spatial mixing on induced cubic regions at one and exponential cut decay for **every** omission policy with complete radius-$N$ consistency. In particular, obstructions at every finite radius would force $\limsup n b_n\ge 2$ and $\limsup n a_n\ge2/5$ for physical prefixes with independent cuts.

**Proof.** The chain rule gives $D_n=\|\nabla F_T\|_1$. Therefore $a_n\le\ell B_n$ and $B_{n+m}\le B_n B_m$. This proves 1 implies 2, which gives 4. The bound $b_n\le5a_{n-1}$ gives 4 implies 3.

The remaining direction uses the alternating signs. Let
$$
L_n=\max_{i=0,1}\sum_{\substack{1\le j\le n\\j\equiv i\bmod 2}} b_j.
$$
The finite inequality is
$$
\boxed{\displaystyle B_n\le \frac{a_n}{\ell}\exp(L_n).}
$$
Fix any prefix and cut vector $x$. Compare the root along the straight segment from $x$ to the all-zero cut, then separately along the segment from $x$ to the all-$\ell$ cut. On the first segment, probabilities at odd distances above the cut can only increase. Those at even distances $j$ can lose at most $b_j$ in their logarithm. On the second segment the roles reverse. Thus for any cut occurrence $v$, at any point on either segment its strict-ancestor product is at least $e^{-L_n}$ times its value $P_v(x)$ at $x$. All cut derivatives have the same sign. Integrating gives respective lower bounds
$$
e^{-L_n}\sum_v x_v P_v(x),\qquad e^{-L_n}\sum_v(\ell-x_v)P_v(x)
$$
on the two absolute root changes. Their sum equals the oscillation. Add the bounds and take the supremum over $x,T$ to get the inequality. This argument allows every component of $x$ to differ, including components at the endpoints.

Under condition 3, for some $c<2$ we have $b_j\le c/j$ for all sufficiently large $j$. Each parity contributes at most $(c/2)\log n+O(1)$ and $a_n\le b_n$. The boxed right side is $O(n^{c/2-1})$, tending to zero. This proves 1.

**From a successful block to weights.** Take $0<q<1$ with $B_N\le q^N$. In any radius-$N$ tree with actual recursion probabilities, let $D_k(v)$ be the path sum below $v$ using these probabilities. Its depth-$N$ prefix is physical by overlap. The descendant messages at the cut are admissible independent inputs. Thus $D_N(v)\le B_N$, even if the rest of the tree is inconsistent with a single region. The geometry and probabilities within this block give the explicit weights
$$
H_v=\sum_{k=0}^{N-1}q^{-k}D_k(v),\qquad
p_v\sum_{w\ {\rm child}}H_w=q\big(H_v-1+q^{-N}D_N(v)\big)\le qH_v.
$$
The weights are at least 1 and at most $\sum_{k<N}(5/(2q))^k$. The same argument works for actual physical recursions. Equivalently, bound a long prefix by full blocks and a remainder. In comparing two pinned regions the common prefix extends to distance from disagreement minus two. The first graph vertex has at most six children and costs a bounded factor, giving strong spatial mixing as in the [graph reduction](../../mixing/README.md#why-this-gives-strong-spatial-mixing).

The boxed inequality has a finite endpoint-only sufficient test, $a_N e^{L_N}<\ell$. It requires no optimization over individual intermediate cut assignments. It is enough to use rigorous upper bounds on the oscillations for $j\le N$. We have not verified this test on unrestricted cubic regions. The converse from ordinary lattice strong spatial mixing to independent-cut contraction is also not asserted.

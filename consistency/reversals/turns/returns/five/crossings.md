# From a nonfull vertex through an entire run to its first nonfull exit

Work on the actual ordered recursion at unit activity. Start at a nonroot vertex $s$ with at most four children. Let $T_l$ sum the first paths to a nonfull descendant $y$ with exactly $l$ intervening vertices, all full. The path has $l+1$ edges. Use the product of the true occupations of its strict ancestors as its mass, counting different paths to the same site separately. In particular $T_0$ moves directly to a nonfull child and $T_1$ crosses one isolated full vertex.

**Theorem.** In the single height $H_s=\sqrt{p_s}$ all the following bounds hold uniformly, even on limiting physical trees. No interval condition on a pair occupation is required.

| Operator | Upper bound on its value at $H$, divided by $H_s$ |
|---|---:|
| $\sum_{l=2}^6 T_l$ | 0.86134 |
| $\sum_{l\ge2} T_l$ | 0.92219 |
| $1.1\sum_{l=2}^6 T_l+\sum_{l\ge7} T_l$ | 0.9921 |
| $\sum_{l\ge2} 1.012^{l+1}T_l$ | 0.994 |

The first row counts the entry from the nonfull predecessor, the entire run and its exit, jointly over all five lengths. The exit vertex is the terminal point. It has no further outgoing charge here. The last row implies exponential decay in the total number of edges even when concatenating arbitrary numbers of these complete runs. For example the plain mass at exactly $n$ edges with any positive number of complete runs and no other steps is at most $\sqrt{33/2}\,(0.994/0.006)1.012^{-n}$ by summing a geometric series.

The operators $T_0,T_1$ are excluded. The [pair-return sum](windows.md) permits both kinds of gap and can stop inside a run. Its [one-step failure in a different height](failure/README.md) is consistent with this theorem.

## The entry mask determines which arms can continue

At a full vertex $v$ record the incoming symbol $i$ of its parent, the symbol $j$ taking the parent to $v$, and the parent's **actual** child set $S$. Subsequent full vertices have the entire five-symbol set as $S$. In the parent's frame remove the parent, its predecessor and all its possible children other than $j$ and the members of $S$ strictly later than $j$. A missing neighbor is already absent. Use the [prescribed rotation](../../../../../mixing/README.md#which-branches-are-impossible) for the frame at $v$.

For arm $k$ of $v$ let $N_k$ be its five potential exits less those deletions. The set $A$ of arms with five remaining exits contains every possible full child. For instance, at a turn into a corner, the other side of the square must have been present and later at the parent if the corner is to be full. A child outside $A$ has at most four exits. Compute the lower occupation $\ell_k$ by the [common-shell comparison](README.md#all-five-arms-see-one-exterior) with these $N_k$, including ordered deletions. Deletions beyond this mask and exterior blocking can only raise that lower bound. In particular $\ell_k\ge1/17$ on an arm outside $A$.

## Backward estimates

For a vector of child coefficients $b$ use a verified upper bound $V(b,\ell)$ for
$$
 \frac{b\cdot x}{M(x)},\qquad x_k=\sqrt{p_k},\quad
 M(x)=\sqrt{1+1/\prod_k(1-x_k^2)},\quad
 \sqrt{\ell_k}\le x_k\le1/\sqrt2.
$$
Indeed $p_v\sum b_k H_k/H_v=b\cdot x/M(x)$. The check uses the [multiplied tangent](suffix.md#integer-verification), with square roots rounded outwards at scale $10^{13}$. Floating point only proposes the bound and point. All final comparisons use rationals.

Write $t$ for the per-edge multiplier, $c$ for the exit multiplier after 2 through 6 full vertices, and $d$ for the exit multiplier after at least 7. The four triples are $(1,1,0)$, $(1,1,1)$, $(1,1.1,1)$ and $(1.012,1,1)$. Define a row operation, using the masks and lower bounds at $(i,j,S)$, by
$$
 B_{ijS}(v,a)=t V\!\left(\left(\max\{a,\mathbf1_{k\in A}v_{jk}\}\right)_k,\ell\right).
$$
The alternatives are disjoint for an actual child. It either ends the run for reward $a$ or is full and continues with the indicated coefficient. This maximum is taken separately at each arm before summing, with the same ordered occupations throughout.

For $d=1$ the program verifies a positive 25-entry table $v_7$ satisfying
$$
 (v_7)_{ij}\ge B_{ij,\mathrm{all}}(v_7,1).
$$
This bounds the remainder at any full vertex numbered seven or later. Induct on the remaining height of a finite tree, or truncate the sum and increase the horizon. No convergence rate of the numerical proposal is needed. For $d=0$ use the zero table. Then use the following successive bounds.

1. At full vertices numbered $r=6,5,\ldots,2$ use $(v_r)_{ij}=B_{ij,\mathrm{all}}(v_{r+1},c)$.
2. At the first full vertex use $a_j=B_{ijS}(v_2,0)$. A direct exit here is forbidden. This is where the actual entry mask $S$ restricts the possibilities for a second full vertex.
3. At the nonfull entry use $t V((a_j)_{j\in S},0)$. A child which is itself nonfull contributes zero, so allowing every child to start a run is safe. There are $5(2^5-2)=150$ nonempty proper entry cases. The empty case has zero mass.

All finite truncations pass to limits by continuity and stabilization of finite geometry.

## Signed occupation costs at both ends

The same estimates allow a further multiplier $\exp(\sum_v D_v)$ on every counted path, with the sum over strict ancestors. In each row let $y$ be its verified tangent point and $b$ its coefficients. For the tail take $V=(v_7)_{ij}/t$. Otherwise use the row's verified upper bound $V$. Let $b_k'$ be the actual alternative for child $k$ using these same downstream bounds, putting zero for a forbidden continuation. Then one may take
$$
 D_v=\frac{\|x-y\|^2}{2\sqrt{66}}
 +\frac{\sum_k (b_k-b'_k)x_k}{\sqrt{33}\,V}
 +\mathbf1_{\text{first full vertex}}\frac1{48}
    \sum_{k\notin A}(p_k-\ell_k).
$$
Use zero cost on a row of zero contribution. For the first term use the [Hessian bound](../tangent/README.md). The second term keeps the loss from the actual entry and exit decisions. In particular an exit that forgoes a larger continuation coefficient contributes to it. At the first full vertex $b_k=0$ outside $A$. On those arms the tangent comparison retains the full displacement from the lower endpoint. The check verifies $y_k>0.24$, giving the last term by $0.24/(2\sqrt{33})>1/48$. The row ratio after including the actual choices is therefore at most $1-D_v\le e^{-D_v}$ times its allotted bound. Multiplying through the same induction proves the assertion.

## Replay

Run `python3 -IB crossings.py` from this directory with Python 3.11 or later. The [verifier](crossings.py) uses [runs.py](runs.py) and no saved pressure tables. The [output](crossings.log) includes upward-rounded estimates of the largest entry bounds. The proof uses the displayed rational caps.

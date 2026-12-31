# An unbounded complete-turn product on induced regions

A [rectangular box](square.md) reaches a product above 14 in just 22 edges and gives a second check of the tube estimates below.

Use the [previous-edge weights](../whole/README.md#a-weight-for-overlapping-pairs) at activity one. On a path to the first completion of $E_{9,6}$ write $G=\prod_{s\prec y} C_s$, starting with fresh weight and omitting the endpoint $y$.

**Proposition.** For every $n\ge1$ there is a physical first completion in $n+32$ steps with at least two further steps available and
$$
 G>1.0745^n/1215^{32}.
$$
In particular $G>14$ is possible by length 3,232. This rules out any constant upper bound on the individual product, even on actual induced graphs with the common exterior. The mass $\prod_{s\prec y}p_s$ of this particular path is less than $0.188^n$. The example does not imply expansion of the sum.

## Construction

Take integer layers perpendicular to $X$ from $-n-45$ through $-5$. Each contains the center on the $X$ axis and its four transverse neighbors. Add the centers from $-4$ through 0 and the 15 sites listed in `check_end` of [tube.py](tube.py). Take all lattice edges induced by these vertices. Start at the leftmost center, taking $+X$ first with the identity frame. Keep going straight, always first in order `04231`.

After 20 edges start the fresh sum at layer $-n-25$. The next $n$ sources, through layer $-26$, are the ones estimated below. After 20 more edges from $-25$, follow the symbols `0000010143` from $-5$, then `34`. The last two symbols give the shared turn from $(1,1,-1)$ to $(0,1,-2)$. The exit can be followed by `23`. Every earlier center in the tube has five children. The [end check](tube.log) deletes each source and earlier siblings in order, testing every possible mark on the terminal word. The omitted layers to the left of $-5$ cannot change these tests. At $-5$ there are five arms, the next centers have incoming symbol zero, and the remaining tests are more than two layers away. Thus this is a first completion from a legitimate fresh starting occurrence.

## Conditional counts in the tube

For each of the $n$ centers $s$ and also its forward child, take a window with 20 layers to either side. All earlier centers have been deleted. Condition on any exterior independent set. The four backward chains have lengths $L_j=19$ or 20 according to which far ends are blocked. With $f(0)=1,f(1)=2,f(m)=f(m-1)+f(m-2)$ their near-end vacancy probabilities are $a_j=f(L_j-1)/f(L_j)$.

Number the four sides in chronological order $4,2,3,1$ with bits numbered from zero. A right layer is in one of 17 states, the 16 side subsets or just the center (bit 16). At the far end assign one to each state disjoint from the five-bit blocked mask and zero to the rest. Propagate 19 times by summing over disjoint successor states to obtain $v(m)$ at the first layer on the right.

With $s$ removed, the total for a right state $m$ when only sides numbered $k\ge j$ at the current layer remain, up to a common left factor, is
$$
 W(m,j)=v(m)\prod_{k\ge j,\ k\notin m}(1+a_k).
$$
Here membership refers to a side bit. The forward occupation is $W(16,0)/\sum_m W(m,0)$. For side $j$, delete the forward center and sides through $j$ and put
$$
 b_j=\frac{\sum_{m<16,\ j\in m}W(m,j+1)}{\sum_{m<16}W(m,j+1)}.
$$
Its two exits, in order, have occupations $1-a_j,b_j$. The backward exit comes first because symbol 2 precedes 1 in every side order. Deleting it leaves the forward probability unchanged since that backward chain is disconnected. Hence side $j$ has odds $a_j(1-b_j)$.

The $16\cdot32$ choices bound each quantity separately. Any further averaging lies in the same intervals, even when ordered deletions change the mixing weights. For each arm $i$ let $Z_i$ be the sum of its exit occupations. For the forward arm use the same bounds one layer ahead, and for each side add its two exit probabilities. There is no current or pending mark in this part of the tube. Using integer square roots rounded outwards at scale $10^{12}$ gives
$$
 1.074587<C_s=\frac{(\sum_i p_i\sqrt{Z_i})^2}{\sum_i p_i}<1.074589,\qquad p_s<0.188 .
$$

Every other strict ancestor is a nonleaf. In the full formula its numerator is at least $(\sum_i p_i)^2/33$ since each child has $Z_i\ge1/33$ including the leaf convention. Its denominator is at most $1.1153\sum_i p_i$, so $C_s\ge1/(33^2\cdot1.1153)>1/1215$. This proves the claim. Run `python3 -IB tube.py` for the [integer checks](tube.log).

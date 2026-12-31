# The proposed 0.01265 allowance fails at step eight

Use the [pair rule and adjusted heights](../adjusted/README.md) at unit activity. Write $h$ for the first pressure height and $g_7$ for the seven-step fit, including its proposed after-state lines. At a mark step out of a full source with a full predecessor and current occupation in $[0.115,0.335]$. A completion sends the after flag. The operator $R_l$ charges the product of the actual source occupations on a first return of exactly $l$ edges, including the final marked source. There can be no earlier charge.

**Theorem.** The following intervals for $R_8g_7/g_7$ hold on finite induced lattice regions at actual completion endpoints.

| Region | Marked sources at step eight | Terminal paths | Strict interval |
|---|---:|---:|---:|
| [70 sites](compact.py) | 169 | 845 | $(0.012662154966,0.012662154967)$ |
| [4 by 5 by 11 box](box.py) | 417 | 2085 | $(0.0160973291,0.0160973292)$ |
| [119 sites](corner.md) | 423 | 2115 | $(0.032334623761,0.032334623762)$ |

Counts are of occurrences, including distinct paths ending at the same lattice site. These examples disprove the sufficient upper bound **0.01265** for the sum over lengths 8 through 500 by positivity. No conclusion against spatial mixing follows. In the same height, a [joint test](joint.md) includes half of the eighth term with all the earlier returns at factor 0.997482.

On [119 sites](corner.md) **every earlier term is zero**. Here length eight alone exceeds 0.013878386237 even if one chooses any height between $h$ and $2h$ after rescaling.

## A single box rules out all eight separate allowances

Take $[0,3]\times[0,4]\times[0,10]$ with all endpoints included. From the graph root $(0,1,5)$ visit its positive $x$ neighbor first. Initialize the standard frame at that child and go straight twice. Both sources before the endpoint $s=(3,1,5)$ are full and the latter has occupation in the marking interval. The straight steps are first in their order. At $s$ the row is 6, the flag after, and just the three preceding sites are gone.

The [exact count](box.log) gives the following lower endpoints for $(R_l g)(s)/g(s)$. Each positive value lies strictly between the entry and that entry plus $10^{-10}$. The initial zeros are exact.

| Length | $g_7$ | $h$ |
|---:|---:|---:|
| 1 through 4 | 0 | 0 |
| 5 | 0.0259716133 | 0.0301128502 |
| 6 | 0.0269505491 | 0.0311200003 |
| 7 | 0.0212821126 | 0.0246087548 |
| 8 | 0.0160973291 | 0.0185229916 |
| 9 | 0.0102648387 | 0.0118468377 |
| 10 | 0.0066823544 | 0.0077267130 |
| 11 | 0.0047721260 | 0.0055186735 |
| 12 | 0.0035778634 | 0.0041423056 |

For **any** height with $h\le g\le A h$ after rescaling, positivity gives
$$
 \frac{\sum_{l\in L} R_lg(s)}{g(s)}
 \ge \frac1A\,\frac{\sum_{l\in L}R_lh(s)}{h(s)} .
$$
This permits heights depending on the entire physical state. For $A=2$ even lengths 8 and 9 alone give more than 0.0151849146. Lengths 8 through 12 give more than 0.0238787607. In particular the proposed separate 0.01265 estimate would require $A>3.77529$.

The same endpoint rules out every numerical allowance in the original [table of sufficient extra bounds](../adjusted/README.md#a-sufficient-test-and-a-compulsory-range-of-gaps). Here are lower bounds in all heights of spread at most two, using only the terms through length 12. Each is strictly above every target in its row.

| Lengths used | Uniform test must allow more than | Proposed allowances and upper cutoffs |
|---|---:|---|
| 7–12 | 0.0361831381 | 0.01274 at 500 |
| 8–12 | 0.0238787607 | 0.00624 at 450, 0.01265 at 500, 0.02325 at 700 |
| 9–12 | 0.0146172649 | 0.00092 at 500, 0.00461 at 550 |
| 10–12 | 0.0086938460 | 0.00190 at 800, 0.00275 at 1000 |

There is substantial slack on the *same* box. Its seven-step sum in $g_7$ is below 0.075, far below the certified uniform 0.9738. Through twelve it remains below 0.12. A bound on the **combined** short and later mass at each state is still viable. The same qualification applies to other weights and powers of the return operator.

## The revised separate allowances also fail

A [direct check of the final marked step](../adjusted/audit/README.md#consequences-for-gaps) gives larger sufficient cumulative thresholds $y$. For each horizon $k$ subtract the certified short factor $\eta_k$ to obtain a proposed **separate** allowance for lengths $k+1$ through $m$. Every resulting number is too small even if the height varies arbitrarily within $h\le g\le 2h$ after rescaling. The cumulative tests are still open.

| Lengths used in the lower bound | Uniform test must allow more than | Revised separate allowances with cutoffs |
|---|---:|---|
| 7–13 | 0.0369590419 | 0.017381 at 500 |
| 8–13 | 0.0246546645 | 0.013055 at 450, 0.017277 at 500, 0.024256 at 700 |
| 9–13 | 0.0153931687 | 0.004834 at 500, 0.007278 at 550 |
| 10–13 | 0.0094697498 | 0.002271 at 800, 0.002838 at 1000 |

For the length-13 term count only paths whose first step from $s$ is $+Y$ or $-Z$. The source $s$ is nonfull, so both children receive the fresh flag. Use their original positions in the child order, including earlier sibling deletions. The [two sums](later.log) over 17,351 and 17,527 marked occurrences, respectively, contribute at least 0.0006813980 and 0.0008704096 in $h$, including the occupation of $s$. The uncounted paths have nonnegative mass. Adding to the strict lower bounds for the completed lengths and dividing by two proves the table. Already the $-Z$ branch alone suffices in the tightest comparison.

In particular, lengths 8 through 13 contribute more than 0.0493093290 in $h$. The old separate target 0.01265 requires spread greater than 3.89797. This is only a necessary condition on such a height.


## Two counting methods

Use the [prescribed order and signed frame changes](../../../../../../mixing/README.md#which-branches-are-impossible). For each branch delete its source and all earlier siblings, including after turns. Each distinct path keeps its own induced mask. The occupation of $v$ in $M$ is
$$
 p_v=Z(M-N[v])/Z(M)=1-Z(M-v)/Z(M)
$$
for the integer count of independent sets $Z$. At every possible charge the inclusive test uses cross multiplication. Pruning when the penultimate source is nonfull is sound because two full vertices are required at the end. On arriving after a charge use the after height, regardless of the terminal degree.

**Small example.** [The Python verifier](compact.py) lists 12 sites followed by four layers in row masks. The root is $(-2,-1,0)$. Visit $(-1,-1,0)$ first and initialize its frame to $(X,Z,-Y)$. Take symbols 4 and 1, visiting $(-1,0,0)$ and then the origin, whose frame is standard and row 102554. The first of these two steps removes the earlier sibling $(0,-1,0)$. A deletion recurrence counts by whether the lowest indexed vertex is occupied. It uses Python integers. The [result](compact.log) also has short sum below 0.038.

**Box.** [The transfer](slab.cpp) enumerates 6743 independent sets on a 4 by 5 layer. Let $F(n)$ count partial configurations with final layer $n$, including exclusions by the current mask. The response to a proposed next layer $m$ is
$$
 \sum_{n\cap m=\varnothing} F(n)
 =\sum_{K\subseteq m}(-1)^{|K|}\sum_{n\supseteq K} F(n).
$$
The inner sums use one upward subset transform and the outer sums a downward transform. In either order all intermediate subsets of an independent mask are in the list. Starting with response one, restrict to allowed masks at each layer and transform. The two five-layer responses meet at the central layer. Multiply the two counts for each allowed middle mask and sum.

Both transforms are computed modulo $2^{64}$ with unsigned integers. The true responses at all five stages are at most $6743^5<2^{64}$, so the resulting residues are exact. Products fit unsigned 128 bits and every cumulative addition is checked before performing it. The [driver](box.py) uses the two words of each total as a Python integer. It checks the total for the full box and recalculates the conditional counts on the path masks.

**Heights and rounding.** Only the logarithm $t=-\log(1-p)$ needs an enclosure. For 70 sites use 56 terms of $\sum p^k/k$ at scale $2^{64}$ with a unit per term and the geometric tail. For the box recursively multiply the scaled power by $p$ and round down at scale $2^{80}$. Its error stays below two units since $p\le1/2$. The first term loses less than one unit and each later term after division and rounding loses less than two. The tail after 80 terms is below one unit. Thus 161 units suffice. Each height is the minimum of nondecreasing lines. Propagate lower and upper sums separately, rounding outwards at every source. Compare ratios with opposite denominator endpoints.

## Replay

With the [canonical walk and first pressure table](../failure/README.md#replay), run from this directory

~~~sh
bash replay.sh walk.txt prices/p1.bin
~~~

The script builds the original seven-step fit, checks the exact log and the SHA-256 of its proposed intercepts, and runs all three examples, including the partial length-13 check against the earlier box log and the verified cumulative thresholds. To reuse the accepted little-endian table, give its path as the third argument. With a saved proposal the small witness also runs alone using `python3 -IB compact.py walk.txt w7.bin`. The box uses GNU C++17 with unsigned 128-bit integers and Python 3.11 or later.

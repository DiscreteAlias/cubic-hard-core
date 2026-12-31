# An immediate return already exceeds the fixed-height targets

Use the [pair stopping rule](../windows.md#a-second-stopping-rule-with-a-larger-frequency) at unit activity and the first height $h$ in the [pressure table](../pressure.md). The flag is inherited on moving to the child of a marked vertex. In particular the next vertex may itself be marked. Write $R_k$ for the first return in exactly $k$ edges.

**Proposition.** On a 49-site induced region, at an actual endpoint of a pair completion,
$$
 1.084635497< R_1 h/h <1.084635498,\qquad
 1.084962115< R_1^2 h/h <1.084962116.
$$
Every endpoint in the first comparison admits an immediate next completion. The first inequality alone disproves both targets with $A=1$ for the pair rule, through 500 and 800. All the operators are positive. Here $R_1^2$ counts two successive immediate returns, whereas $R_2$ would forbid the first one.

## Counting the graph

Take the full lattice ball of radius two about the origin, the three sites $(x,0,0)$ for $-5\le x\le -3$, and the sites of the third shell with
$$
 (x,\max(|y|,|z|))\in\{(-2,1),(-1,2),(0,2),(1,1),(3,0)\}.
$$
Use the induced graph. Start at the left tip, take the positive axis step first with the identity frame, then go straight to the origin $s$. The nonroot axis order is `04231`. The sources from $x=-2$ through the origin and all five children of the origin have five children. The preceding source at $-3$ and all 25 grandchildren are nonfull. Thus the calculation includes both ends of a run of exactly four full sources. The mark at $-1$ delivers the path to $s$. The origin and all five of its children are marked.

The [exact check](continuation.py) forms the adjacency masks directly. For any vertex $u$ in an ordered subgraph $J$, the occupation is $Z(J-N[u])/Z(J)$, where $Z$ counts independent sets by including or excluding the last vertex. Delete earlier siblings at every branch. In particular the occupations at $-1$ and at the origin are $103137320/351046363$ and $92711739/495818086$. For the height, enclose $-\log(1-p)$ by the first 31 positive terms with the remaining tail at most $p^{32}/(32(1-p))$. Every slope is nonnegative. Read the intercepts of the verified table at flag two throughout these endpoint comparisons. The [output](continuation.log) includes all five child probabilities and the exit degrees.

For a smaller witness, take the three tip sites as above and the five-site cross $|y|+|z|\le1$ on every layer $-2\le x\le1$. The [23-site check](witness.py) gives $1.057175698<R_1h/h<1.057175699$ on a run of length three. It uses 24 terms for the logarithm and the analogous remainder. See the [output](witness.log).

## What a different terminal height has to pay

Suppose $h\le g\le Ah$ and $R_{\le n}g\le\eta g$ uniformly, $n\ge1$. Write $i$ for the five children of $s$ and $j$ for a child of $i$. At a marked child we must have $g_i\ge\max(h_i,p_i\sum_j h_{ij}/\eta)$. Applying the same inequality at $s$ gives
$$
 A\ge\frac{p_s}{\eta h_s}
 \sum_i\max\left(h_i,\frac{p_i}{\eta}\sum_j h_{ij}\right).
$$
On the 49-site graph the bound exceeds 1.08994146 at $\eta=1$ and 1.09516748 at $\eta=0.997$. This leaves the factor-two test open. No lower bound here rules out a change of height outside this comparison or contraction of a higher power. The first-return criterion and the proven tails are unchanged.

## Replay

From the parent directory, with the [canonical walk](../../degree.md#replay) supplied, choose a new directory for the tables.

~~~sh
EXPORT_PRICES="$PWD/prices" bash replay.sh walk.txt
python3 -IB failure/witness.py walk.txt prices/p1.bin
python3 -IB failure/continuation.py walk.txt prices/p1.bin
~~~

The replay checks the table hashes. The graph checks need just Python 3.11 or later, the walk and the first table.

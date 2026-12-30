# Sharp conditional maxima with one missing site

Consider the [ordinary potential](../../feasibility/ordinary.md) at a child of a five-child source with incoming symbol 0 at unit activity. Use [the one-hole convention](holes.md). Exactly one of the seventeen visible sites in the source's second shell is absent. The back-axis offset $-2X$ is outside this list. Coordinates below are in the **source** frame.

| Exit | Maximizing hole | Sharp one-hole maximum | Sharp full-shell maximum |
|---|---|---:|---:|
| 1 | $-X-Z$ | $798091661063/109400802$ | $1221123168639/334120382$ |
| 2 | $-2Z$ | $203261389614/1183099$ | $279116272771/1647878$ |

Both columns allow every physical continuation. On exit 1 the peak rises from about 3,655 to 7,295 and on exit 2 from about 169,379 to 171,804. This compares the **destination potential**. It does not compare the increment, the derivative or any root boundary influence. The original one-hole source has $V\le-145613$. Exit 0 has potential zero when it can cross. Exits 3 and 4 never cross zero.

The [complete table](peaks.log) gives the reduced sharp fraction for every eligible hole on either turn. Ineligible holes leave four children and negative potential. After each turn header the columns are hole index, three coordinates, numerator, denominator, two witnessing masks $u,w$ and number of values of $u$ requiring full expansion over $w$. Index 12 with coordinates $(0,0,0)$ stands for no hole. All sets use lexicographic order with the lowest bit first.

## Physical odds and common conditioning

After deleting the source center and earlier siblings, the child has its five neighbors $D$. Write $R$ for the other twelve second-shell offsets before removing the hole. Define $U$ to contain the thirteen sites of the third shell touching $D$, and $W$ the other 24 touching $R$. Masks always refer to these original sets. In the chosen child frame, with $m_j$ the occupation indicator at neighbor $j$, the two polynomials are

$$
-174476-602664m_2+607393m_4-267370m_0m_3,\qquad
-200206+994072m_1-483356m_3.
$$

Their expectations in their respective ordered children are the quantities optimized. The child frame has axes $(Y,X,-Z)$ or $(-Y,X,-Z)$, respectively.

The search enforces the conditional odds simultaneously. Fix the third-shell free set $T=u\cup w$ after conditioning farther away. Given an occupied subset $B$ of the retained second shell, the third shell contributes exactly $2^{|T\setminus N(B)|}$ configurations. If an unblocked second-shell site $z$ is switched on with the other core spins fixed, this factor changes by

$$
2^{-|[T\cap N(z)]\setminus N(B)|}.
$$

The same $T$ applies to every such switch and every pin pattern in the core. Taking a ratio of sums implements partial conditioning. The upper search sums in the opposite order for efficiency.

## Upper bound

After the ordered deletion keep the surviving source neighbors, visible second shell minus the indicated hole, and the 37 potential adjacent third-shell sites. Condition on all other vertices. This includes $-2X$ if present. No occupied conditioned vertex can block a surviving source neighbor or a visible second-shell site. The former have all possible neighbors in the source core or absent. The latter have only source neighbors and the retained third shell as neighbors. The 37 vertices themselves are pairwise nonadjacent. The conditional region therefore has some subset of the 13 sites $U$ adjacent to the child star and some subset of the other 24 sites $W$. Any pair of subsets is realizable in a finite induced graph by discarding all other sites. Maximizing the conditional ratio bounds arbitrary exteriors and their limits.

Write $D$ for the five neighbors of the child, $A$ for the remaining present second-shell offsets, and $L$ for the set of later siblings of the chosen exit. For exit 1, $L$ is empty. For exit 2 it is $\{Y,Z\}$. For a fixed subset $u\subseteq U$ of present vertices and $r\subseteq A$ of unblocked vertices, let $C(r,u)$ be the pair of potential numerator and partition function in the graph on the child, $D,L,r,u$. These pairs are computed by summing over occupied subsets of $u$ and $L$. The remaining free sites of $r$ give a power of two. Sum over unblocked subsets of $D$, with the empty subset counted twice since the child center can then be either vacant or occupied.

For a set $w\subseteq W$ of present vertices the final pair is
$$
\sum_{s\subseteq w} C(A\setminus N(s),u).
$$
In particular its ratio cannot exceed the largest ratio for $C(r,u)$ over $r\subseteq A$. Sorting the subsets $u$ by this upper bound and stopping once the bound reaches the incumbent is sound, including ties. The subsets of $W$ that become isolated after the indicated hole only multiply the numerator and denominator by the same factor.

Each entry of the first table counts at most $2^{33}$ assignments and the absolute value attached to each assignment is less than $2^{20}$. This bounds all partial sums by $2^{53}$. Before the second subset sum, each selected pair is checked to have both absolute entries below $2^{39}$. There are at most $2^{24}$ terms in any subsequent sum, hence absolute entries stay strictly below $2^{63}$. Signed 128-bit cross products suffice.

The upper search and independent witness replay give sharp maxima over physical finite regions and their closure. They do not establish attainment by a stationary process or by a child with unbounded continuation.

## Replay

Run `bash consistency/reversals/holes/peaks.sh` from the repository root with Bash, GNU C++17 and Python 3.11 or later. Allow 1 GiB of RAM. The [integer optimizer](peak.cpp) makes 82 expansions over all $2^{24}$ masks of $W$ and compares the output with the recorded table. The [separate check](attain.py) rebuilds the two shells by reachability, deletes the earlier siblings and counts by branching on a vertex or its closed neighborhood. It factors each child's odds into five successive vacancies and checks the exact potential. Run `python3 -B attain.py peaks.log` in this directory for just the 26 witness checks.

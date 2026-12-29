# A finite certificate at distance five

Write $S_j=\{x\in\mathbb Z^3:\|x\|_1=j\}$ and $B_j=\bigcup_{i\le j}S_i$. Every retained vertex carries hard-core activity one. For an induced graph $G$ containing the origin, let $p(G)$ denote the fraction of independent sets containing the origin.

## Statement and boundary convention

For $0\in H\subseteq B_4$, let $C\subseteq S_5$ be the retained boundary. Define $\Delta(H,C)$ as the largest difference of root occupation probabilities under two assignments on $C$. The boundary is fixed and every site in $B_4\setminus H$ is absent. Then

$$
\max_{H,C}\Delta(H,C)=
\frac{38720742310318440470717921}{93680892710744329246381921}
-\frac{801430887759}{25149948757534}
=0.381459828013046\ldots .
$$

Equality holds exactly when $H=B_4$ and every site of $S_4$ has a neighbor in $C$. With the full boundary required, the unique maximizing interior is the full ball. If omissions on the boundary are allowed, there are ties. For example deleting any one site of $S_5$ preserves coverage. This statement concerns a fixed ambient distance and makes no claim about an arbitrary graph-distance boundary or holes pinned to occupied states.

## Monotonicity

Use the bipartite order with even occupation and odd vacancy increasing. In these coordinates the hard-core constraints are inequalities $x_{\rm even}\le x_{\rm odd}$. Feasible configurations are closed under coordinatewise minimum and maximum. The uniform law and its pinnings are log-supermodular and hence positively associated by the FKG inequality. Monotonicity under pinning also follows directly by running common random single-site updates in the two systems. A trial is either to empty a free site or to occupy it if permitted, each with probability one half. Such an update preserves the order. The finite chains converge since each can reach the empty free configuration and is aperiodic.

At connected sites the influence of a single pin is strict. Couple the two chains with opposite values at the pin in stationarity. A specified sequence of updates first empties all free sites and then tries to occupy the successive sites along a shortest path from the pin to the target. This positive-probability sequence propagates disagreement to the target. The path has no chords. Comparing one fixed value with the unpinned law gives strictness whenever both values have positive probability.

The two extreme assignments on $C$ are all vacant and all occupied. Their difference is
$$
p(H)-p(H\setminus N(C))\le p(H)-p(H\cap B_3).
$$
Filling $S_4$ can only increase the first term. For fixed retained $L\subseteq S_1\cup S_2$ and missing $M\subseteq S_3$, write $p_2=p(\{0\}\cup L)$, $p_3(M)=p(\{0\}\cup L\cup(S_3\setminus M))$, and $p_4(M)$ for the same graph with $S_4$ added. It remains to optimize $p_4(M)-p_3(M)$. The certificate proves that every choice except $L=S_1\cup S_2$, $M=\varnothing$ gives at most
$$
d=381459828/10^9.
$$
For the full inner choice the gap exceeds $d$. Each missing $S_4$ site strictly reduces the first term, and incomplete coverage by $C$ strictly raises the second term if the interior is full. This proves the equality criterion.

## Reduction on the two inner shells

The first upper bound is $p_2-p_3(\varnothing)$. For an occupied set $T\subseteq L\cap S_2$ put $a(T)=|(L\cap S_1)\setminus N(T)|$ and $b(T)=|S_3\setminus N(T)|$. Conditional counts for the third-shell graph are $2^{b(T)}$ with the root occupied and $(1+2^{a(T)})2^{b(T)}$ in total. The second-shell counts omit the factor $2^{b(T)}$. The verifier evaluates these sums simultaneously over all retained $S_2$ masks by the subset-sum transform. It uses the 48 signed coordinate permutations first on $S_1$ and then the stabilizer of each retained $S_1$ mask on $S_2$. Of the $2^{24}$ labeled choices, 2,187 pass the strict test $p_2-p_3(\varnothing)>d$, forming 87 orbits.

## Upper bound for the fourth-shell endpoint

In the graph defining $p_4(\varnothing)$ let $R$ indicate root occupation and $X_i$ indicate vacancy at $i\in S_3$. Put $w_i=\mathbb E X_i$, $h_i=\operatorname{Cov}(R,X_i)$. Deletion amounts to conditioning on vacancy. For any $M$,
$$
p_4(M)\le \min\left(p_2,\ p_4(\varnothing)+
\frac{\sum_{i\in M}h_i}{\prod_{i\in M}w_i}\right).
$$
Indeed the covariance with $\prod_{i\in M}X_i$ is at most the sum of the individual covariances. Couple the laws conditional on $R=1,0$ monotonically. The difference of the two products is at most the sum of the coordinate differences. Multiply expectations by $\Pr(R=1)\Pr(R=0)$. Positive association gives the lower bound on the denominator.

The verifier computes all $w_i,h_i$ by exact variable elimination on $B_4$. Deleted sites have their spins forced vacant. The filled graph determines separators and only original lattice edges impose exclusions. For each assignment of the later neighbors of a vertex, its message sums the product of child messages over permissible spins. The final empty separator gives the count. Propagating the outside counts backward through these products gives every single-site vacancy count, once with the root free and once with it occupied. The maximum separator has size 18.

## Lower bound for the third-shell endpoint

For $A\subseteq S_3$ let $U_A,V_A$ be the occupied-root and total counts from the preceding two-shell sums with factor $2^{b(T)}$, restricted to $A\subseteq N(T)$. A deletion mask $M$ multiplies each summand by
$$
2^{-|M|}\prod_{i\in M}(1+\mathbf1_{i\in N(T)}).
$$
Thus $p_3(M)>q$ is equivalent to
$$
F_q(M)=\sum_{A\subseteq M}(U_A-q V_A)>0 .
$$
Every $q$ used here satisfies $q<1/9$. If a coefficient is negative, some contributing $T$ must have $a(T)\ge4$. Such a $T$ touches at most two of the six sites of $S_1$. For each of the 15 pairs of sites in $S_1$, collect all $S_2$ sites whose inner neighbors lie in that pair and enumerate all subsets of their combined $S_3$ neighborhoods. This covers every possibly negative coefficient. Together with all sets of size at most three there are exactly 56,758 distinct supports. Inclusion-exclusion over untouched markers computes their counts from the subset-sum tables.

Remove from consideration any $S_3$ marker with no retained neighbor in $S_2$. At the lower endpoint its deletion is irrelevant, so the upper bound may count every such marker as deleted. For the active markers fix the number $k$ of deletions. Bound the product in the upper endpoint using the $k$ smallest vacancy probabilities. Subdivide the possible sum of the upper-rounded covariances of the $k$ selected markers into intervals $[A,B]$. The right endpoint gives an upper bound $q$ on $p_4(M)-d$. If $p_3(\varnothing)>q$, monotonicity suffices.

Otherwise assign each nonconstant coefficient of $F_q$ equally among its incident markers. For a selected marker $i$, include its singleton coefficient, half the sum of the $k-1$ smallest incident pair coefficients, and one third the sum of the $\binom{k-1}{2}$ smallest incident triple coefficients. For higher degrees include all negative shares and discard positive shares. A cheaper first pass does the same with the triples. These scores $s_i$ satisfy
$$
F_q(M)\ge U_\varnothing-qV_\varnothing+\sum_{i\in M}s_i.
$$
If $\widehat h_i$ are the rounded covariances and $\sum_{i\in M}\widehat h_i\ge A$, then for every $\mu\ge0$ the last sum is at least $\mu A$ plus the sum of the $k$ smallest $s_i-\mu\widehat h_i$. The verifier searches for a multiplier that makes this bound strictly positive. Only a positive evaluated bound certifies an interval. Failed intervals are bisected, with a hard failure on an uncertified singleton.

## Reproduction

Run the following in the directory containing the source.

```sh
g++ -O3 -std=c++17 -Wall -Wextra -ftrapv verify_r5.cpp -o verify_r5
./verify_r5
```

The verifier uses only integer arithmetic. Probability bounds are rounded outward at scale $10^9$, with the strict full-gap check at scale $10^{12}$. The fourth-shell count operations use checked unsigned 128-bit sums and products. Third-shell counts fit signed 64-bit integers because $B_3$ has 63 sites and excludes at least one assignment. The remaining signed computations use 64-bit or 128-bit integers with overflow trapping enabled by the command above. The run certifies 3,232 active cardinalities through 3,515 intervals, of which 664 use monotonicity, 2,753 use pairs, and 98 use triples. The maximum bisection depth is five.

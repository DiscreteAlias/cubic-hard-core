# Three steps of site consistency still permit persistent boundary influence

Lunars Research · 29 December 2026 · Computational proof and reproducibility note

**Result at unit activity.** A tree obeying the full three-step overlap rule has a root occupation probability gap greater than **0.064** at every depth. A second allowed policy has gap greater than **0.0605**. Either example disproves uniform decay over the unrestricted class. These are rooted computation trees. Whether all induced subgraphs of the cubic lattice have strong spatial mixing at one remains open in this work.

**A stronger obstruction to contraction proofs.** No cut pins are necessary. Two finite trees can share arbitrarily many initial levels, then differ by more than 0.060 at the root. This rules out uniform one-step contraction on the whole prescribed class even with uniformly bounded, uniformly positive weights that see the entire tree. The finite ending argument and the derivative proof are given below.

**What still works on the lattice.** The new weights $\sqrt{W_s p}$ use three shells of geometry and the true marginal. For a suitable neighbor order they give a ratio below 0.991 at every nonroot row except possibly those with five children, $0.12<p<0.36$, at least eight holes and at least three holes in the third shell. Two exact induced regions explain why the earlier fits needed revision. The accompanying code checks all orientations by signed permutation symmetry.

## Reproduction and extensions

* The [uncompressed reconstruction](reviews/gap/README.md) strengthens A to **at least 0.0660002** on every cut and on two finite unpinned trees of height at most $n+9$ agreeing through depth $n$ in their paths. Every one of the 58,227,567 labelled rows was checked with exact integer products. The stronger margin also gives a [larger exponential factor](reviews/gap/README.md#stronger-root-response-from-the-raw-margin) for the root response. The original bounds and proof below remain independently replayable.
* [Finite audit and exponential growth at the root](reviews/finite/README.md) upgrades the maximum-over-nodes estimate below. For each depth, one finite unpinned tree has a lower bound growing exponentially at its root, using the positive row margin. It concerns the prescribed abstract tree class.
* [Independent geometry replay](reviews/geometry/README.md) uses the public quotient to recover the two reported conflicts and a shorter one common to both policies after prefix 33.
* The [verification commands](#what-is-reproducible) use the root of this repository as their argument. The review folders contain additional standalone tests.

## The class being tested

Use the [public labelled walk construction](https://github.com/DiscreteAlias/cubic-hard-core/blob/11001aad18dc9760fec7728a2384a10b485c0395/mixing/walks.cpp) with memory 12, extra words enabled, the five neighbor orders and all of its frame reflections. A tree node is a path occurrence. The seed is public raw state 1, just after symbol 0, with a missing back neighbor. The label only gives an upper bound on allowed children.

At a node centered on $v$, a mask records all available sites of the 63-site Manhattan ball $B_3(v)$ in its own signed frame. The center is present and the back neighbor absent. The other five first-shell bits must agree exactly with the child choices. Every retained edge must be legal in the labelled automaton. On a step to $u$, let $D$ consist of $v$, its back neighbor and the neighbors earlier than $u$ in the fixed order. Expressing both masks in common coordinates, require
$$
M_u\cap B_3(v)=(M_v\setminus D)\cap B_3(u).
$$

There are 38 equations per edge, even for currently unreachable positions. Every site queried within three steps of a common prefix stays in all intervening balls. Its bit is therefore forced until an ordered deletion removes it. This includes inward returns and all four outward neighbors at perpendicular two-step reunions. The 25 sites outside the preceding ball are new choices. Equal availability does not imply equal probabilities in subtrees with different earlier deletions.

## How the adversary chooses a site

Let $R$ denote odds, $p=R/(1+R)$ and $t=\log(1+R)$. For the full walk tree first propose odds and a positive-response direction by 62 iterations on its child-multiset quotient. Initialize $(R,v)=(0.3,1)$ and in parallel form
$$
z_i=\prod_{j\in C_i}(1+R_j)^{-1},\qquad
R'_i=0.44R_i+0.56z_i,\qquad
w_i=\frac{z_i}{1+z_i}\sum_j v_j,\qquad v'_i=\frac{w_i}{\max_k w_k}.
$$
Use the last maximum as $\rho$. This is a heuristic for *choosing* the tree. All proof inequalities use the actual tree obtained, independently of the accuracy of this approximation.

At each raw label enumerate legal two-step prefixes of the full walk and group all third steps by physical endpoint. Consider only the 25 entering sites. A site with no query, or any illegal final step among those routes, is absent. For every other site, try deleting it simultaneously at the end of **every** route to it. At such endpoints put $R'=v'=0$. For each affected ancestor back to the current label put
$$
q=\prod_j\frac{1+R_j}{1+R'_j},\quad
R'=qR,\quad
v'=\frac{q(1+R)}{1+qR}\,v+\frac{qR}{1+qR}\frac{\sum_j(v'_j-v_j)}{\rho}.
$$
Omit the site when $\Delta v>b\Delta t$ at the current label. The separate trials all use the full reference tree. The selected omissions are then applied together. These decisions never overwrite carried bits.

* **A** uses $b=1.540$ throughout.
* **B** uses a price from the shortest label history. Traverse the raw automaton breadth first, visiting symbols in increasing order. At the empty label and its five direct successors take $a=1.163$. On every other first discovery of $j$ from $i$, set $a_j=1.163+0.600(\rho(v_i/R_i-a_i)-1.163)$. Use $b_i=1.550+0.500(a_i-1.163)+0.300(v_i/R_i-2.326)$. This choice uses one representative incoming history per label.
* **Control** uses $b=1.275$. It passed only a local contraction test. The earlier two policies that are known to decay used a different rule, repairing a fixed list of nominal omissions.

A sweep with shorter word memories helped choose A and B. These searches optimize neither the price nor the obstruction. The initial overlap is the intersection with a virtual preceding ball centered at $(-1,0,0)$, filled except at $(-1,0,0)$ and $(-2,0,0)$. This choice also fills unused third-shell positions in the overlap. The seed's other 25 bits use the policy. At later steps the construction applies the stated deletion and signed-frame change on the whole overlap.

## Verification on the labelled graph

The public raw graph has 20,376,419 states and its quotient has 4,749,044. At the nonempty labels there are 392,562,542 candidate entering sites counted with their labels. The counts below distinguish selections over raw labels from occurrences in the reachable graph. The repeated checks for A reproduce the same graph.

| Quantity | A | B | Control |
|---|---:|---:|---:|
| Selected omissions | 4,363,196 | 6,166,340 | 6,998,525 |
| Reachable labelled states | 58,227,567 | 58,760,342 | 56,495,507 |
| Checked edges | 209,920,789 | 211,514,246 | 202,564,190 |
| Overlap equalities | 7,976,989,982 | 8,037,541,348 | 7,697,439,220 |
| Quotient rows | 20,022,060 | 20,855,220 | 19,452,646 |
| Estimated linear factor | 1.00142278221 | 1.00186867147 | 0.997809481852 |

The constructor translates child coordinates into the parent. A separate pass computes the inverse signed projection and checks the overlap, missing back edge, center, every child decision and every label transition before compression. Each raw label has a unique final symbol, checked on incoming edges. Finite-depth hashes propose an equitable partition. For every member the verifier compares the sorted multiset of child classes exactly, preserving multiplicities. It also compares the supplied public quotient graph to the labelled representatives row by row. A hash collision cannot validate a false multiset identity.

### All depths from two integer inequalities

In probability coordinates the map is
$$
P_i(x)=\frac{A_i(x)}{1+A_i(x)},\qquad A_i(x)=\prod_{j\in C_i}(1-x_j).
$$
An early leaf returns $1/2$. The map reverses order. Find vectors in $[0,1]^N$ with $P(U)\le L$ and $P(L)\ge U$. Starting with all-vacant and all-occupied probabilities 0 and 1 at a cut, the lower root vector after each step is at most $L$ and the upper one at least $U$, reversing the cut choices at each step. Hence $U_0-L_0$ is a lower bound for the root probability range at every depth. Only the measured root needs $U_i>L_i$. The reversed ordering allowed elsewhere handles forced or terminal states.

With $S=2^{52}=4503599627370496$, the verifier rounds down successively in $(1-U_i)\prod_j(1-L_j)$ to check it is at least $U_i$. It rounds up in $(1-L_i)\prod_j(1-U_j)$ to check it is at most $L_i$. The checks use unsigned 128-bit products of integers bounded by $S$. The vectors are regenerated in memory. Numerical iterations only propose entries.

| Probability check | $S L_0$ | $S U_0$ | Gap numerator | Minimum integer slack |
|---|---:|---:|---:|---:|
| A | 938564962137868 | 1226795338289580 | 288230376151712 | 56,290 |
| B | 943008143946670 | 1215563228142105 | 272555084195435 | 19,661 |

The two certified lower bounds need not have the same ranking as the diagnostic factors. Neither number is an estimate of the exact limiting gap.

An earlier check in **odds** used $F_i(x)=\prod_j(1+x_j)^{-1}$, denominator $10^{16}$ and ceiling division at each factor of $F(U)$, floor division at each factor of $F(L)$. The A root numerators are 3159266437591946 and 3164531037339215. The B numerators are 3146050797166195 and 3151310109927862. Minimum integer slacks were 2,498,578 and 2,498,134. The upper comparison entries are at most one, so the odds bounds start even from a vacant versus free level. A already gave a probability gap exceeding 0.0003038 in these narrower comparisons. The probability proof uses a new pair of vectors, a different normalization and different integer tests. It shares the graph code.

For the control only, the integer box satisfies the opposite inward inequalities $F(U)>L$, $F(L)<U$ with positive widths and $\sum_j U_i(U_j-L_j)/(1+L_j)\le0.99882635(U_i-L_i)$. This gives contraction on the box. Entry from arbitrary boundary messages has not been proved for the control.

### A check just outside the horizon

Both trees reach $(6,2,0)$ after the moving-frame prefix 00000010. The suffixes below take geodesics of length four. Each penultimate site is reached by two surviving routes. Both final steps are legal under the full earlier deletion history. The policy retains only one of them.

| Policy | Kept suffix | Suffix with last step omitted | Penultimate site | Common target |
|---|---|---|---|---|
| A | 4241 | 2340 | $(5,1,1)$ | $(5,0,1)$ |
| B | 2430 | 3241 | $(5,1,-1)$ | $(5,0,-1)$ |

The code records the contrasting bits during graph generation. A separate signed-axis implementation replays the full physical paths and deletion histories. Each target is four steps from the branch point, beyond its ball. A single induced graph cannot give both answers here. Four-step consistency rules out these specific witnesses. It remains open whether another omission policy can pass that stronger test.

## The obstruction persists with finite, unpinned endings

**Finite theorem.** For every $n\ge1$ there are two finite trees in the same three-step class with identical labelled masks at depths less than $n$ and identical paths through depth $n$. Their heights are at most $n+41$. Every vertex has activity one. Their root probabilities differ by more than **0.060**. This is a statement about two trees with different continuations. The earlier 0.064 statement uses two boundary conditions on one tree.

### Constructing legal finite endings

Start with A. At a node one may stop the ordinary policy by setting all 25 entering bits to zero here and at every subsequent node. Preserve every inherited bit, including ones outside the immediately queried neighborhood. Compared with A each resulting mask is a subset at the corresponding occurrence, by the monotonicity of the prescribed translation and deletion. Retained transitions are therefore legal. Nothing removed in the overlap is reintroduced. The first stopped mask has at most 38 sites, and the number strictly decreases at every surviving step because the center is removed. This termination has height at most 37. There are no artificial boundary values.

The probability proof is rerun with a slightly smaller opening. With $S=2^{52}$ its seed integers are $947476427420268$ and $1217692405062498$. Its smallest integer slack is 56,278. The gap is $270215977642230/S>0.060$. We must additionally show that actual finite endings attain both sides.

For each labelled state the checker in closures.inc evaluates the stopped probability by recursion. The cache key is the inherited mask and last symbol. Hash matches require exact key equality. The other label information is unnecessary because each retained path is legal by the subset argument. For each quotient class $i$ take $h_i$ to be the minimum **lower** bound for the stopped probabilities of its members and $\ell_i$ the maximum **upper** bound. For every member some finite continuation attains at least $h_i$ and some finite continuation attains at most $\ell_i$. Initially the two continuations may be identical.

Update in this order, with grid rounding at every multiplication and at the final division,
$$
h\gets\max\{h,\lfloor P(\ell)\rfloor_S\},\qquad
\ell\gets\min\{\ell,\lceil P(h)\rceil_S\}.
$$
The floor and ceiling denote the corresponding directed evaluations on the grid. An update either retains an attainable bound or uses one ordinary step with independent child continuations. All children preserve their inherited masks. Multiset equality suffices even when their labels differ. Induction preserves the two existential assertions and adds at most two levels per round.

| Round | Classes missing either comparison $h_i\ge U_i,\ \ell_i\le L_i$ | Smallest signed margin in grid units |
|---|---:|---:|
| 0 | 20,022,056 | −1,082,225,282,249,751 |
| 1 | 12,132 | −138,224,593,042,434 |
| 2 | 0 | 45,036 |

At the requested frontier choose the high or low endings of height at most $37+4=41$ independently at each occurrence. Above that level keep A. The comparison inequalities reverse the two bounds at each step and prove the finite theorem. Taking $n$ one larger gives identical masks through any prescribed level.

### Why true probabilities cannot repair the whole tree class

This implication needs care because two finite endings can have very different messages. Suppose every such finite tree admits weights $0<m\le H_i\le M$ with common constants and
$$
p_i\sum_{j\in C_i}H_j\le\rho H_i,\qquad \rho<1 .
$$
Allow the weights to depend on the **whole tree**, including all true probabilities. Fix a common prefix of length $n$ and two legal endings at each depth-$n$ occurrence as above. Every mixture of the endings is legal. In log messages $t=-\log(1-p)$ each incoming partial derivative has magnitude $p_i$. At any actual mixed tree the sum of the absolute path derivatives from level $n$ is
$$
D_n=\sum_{|w|=n}\ \prod_{i\text{ strict ancestor of }w} p_i
\le (M/m)\rho^n .
$$

Switch one ending at $w$. Its message changes by at most $\log 2$. One step inward the message difference is at most half as large, and so on. Along this change the log of a parent's $p$ has derivative of magnitude $1-p\le1$ in the varied child message. The product of path derivatives thus changes by at most a factor $\exp(2\log 2)=4$, relative to either endpoint. By integration, the change of the root probability is at most $4\log 2$ times the path product evaluated at either actual endpoint. This uses $|dp/dt|\le1$. No inequality for a hypothetical intermediate tree is needed.

Independently choose the second ending at each occurrence with probability $s$. Differentiate the expectation of the root probability in $s$. By the product rule this derivative is the sum over occurrences of the expected difference on switching that one ending. The endpoint estimate, averaged over its own independent choice too, bounds its absolute value by $4\log 2\,\mathbb E_s D_n$. Integration from zero to one gives
$$
0.060 < 4\log 2\ \sup D_n\le 4\log 2\,(M/m)\rho^n .
$$
This is impossible for all $n$. In particular the obstruction applies to every bounded, uniformly positive geometry-and-probability rule with a uniform contraction factor in the prescribed tree orders. No continuity of the weights is used.

There is a quantitative consequence. Define the actual staggered response by $A_i=p_i(1+\sum_j A_j)$. This identity follows by differentiating the log message in alternating log activities, or simply by unrolling the positive derivative sum. Every vertex has at most five children, so $p_i\ge1/33$. Let $K$ bound $A_i$ over all nodes of all the mixed trees for this $n$. Using $A$ itself as a weight gives $D_n\le33K\exp(-n/(33K))$. Consequently, for some node of some finite tree of height at most $n+41$,
$$
A_i\ \ge\ \frac{n}{33\log(50n)}.
$$
Indeed if $33K\ge n$ this is immediate. Otherwise use $0.060<4\log 2\, n\exp(-n/(33K))$ and $4\log 2<3$. This lower bound concerns the maximum over nodes. It makes no claim of diverging response on a physical lattice region.

## Geometry and the actual occupation probability

For a finite induced graph with distinguished site $v$, write $s$ for its missing sites in the punctured radius-three ball and $p$ for its **actual** occupation probability at activity one. For neighbor order $u_1,\ldots,u_d$, evaluate each $p_i$ in the graph after deleting the parent and all earlier neighbors. Put $t=-\log(1-p)$. The exact product identity and absolute derivatives are

$$
\prod_i(1-p_i)=\frac{p}{1-p},\qquad
\left|\frac{\partial t}{\partial t_i}\right|=p .
$$

The identity follows by conditioning the parent vacant, then requiring all its neighbors vacant one at a time. It also holds on the abstract trees. The new weights are $h(s,p)=\sqrt{W_s p}$. For $d>0$ the squared one-step ratio satisfies

$$
\left(\frac{p\sum_i h(s_i,p_i)}{h(s,p)}\right)^2
\le \frac{\sum_i W_{s_i}}{W_s}\,\alpha_d(p),\qquad
\alpha_d(p)=dp\left(1-\left(\frac{p}{1-p}\right)^{1/d}\right).
$$

Apply Cauchy–Schwarz to $\sum_i\sqrt{W_{s_i}p_i}$ and AM–GM to the vacancy probabilities. A leaf has ratio zero. Only the actual parent probability and child geometries remain in this upper bound.

For $x=(p/(1-p))^{1/d}$ the sign of the derivative of $\alpha_d$ is that of $d-(d+1)x-x^{d+1}$. At the unique interior maximum its value is $x^{d+1}$. Hence a proposed rational cap $0<c\le1$ works for every $p\in[0,1/2]$ exactly when $(d-c)^{d+1}\le c(d+1)^{d+1}$. On the two sides of the maximum it suffices to test the inner endpoints and the derivative signs. Write $q=p/(1-p)$. For positive $p$ test $\max(0,1-c/(dp))^d\le q$ and compare $d^d$ with $q(d+1+q)^d$. All acceptance tests use integers or rational numbers.

### Both exterior parities at once

Use 62 bits for the punctured ball, ordered by distance then lexicographic coordinates. A set bit is a missing site. Starting from the full ball, take every ordered child after completing the fourth shell. Identify signed permutations. The closure has 25,073 shapes and 1,129,053 masks with their orientations distinguished. For each shape let $B$ be its center probability on that fourth-ball completion. For $d\ge5$ let $L$ be the center probability on the fifth-ball completion after **filling** all missing second-shell sites. Only 108 distinct fifth-ball counts are needed.

Filling second-shell holes raises the center marginal weakly. Indeed, on a bipartite graph the heat-bath update with a common uniform random number preserves the order increasing in occupation on even sites and increasing in vacancy on odd sites. Compare the chain with these even sites forced vacant to the unrestricted chain, starting empty in both cases. The finite chains converge because emptying and refilling is possible and there are self loops. This proves the comparison. Adding the fifth shell instead weakly decreases the center marginal by the same coupling on the opposite parity. Thus the true fifth-ball value is at most $L\le B$.

With the fourth shell present, all child masks are known even for a larger exterior. The first table passes on every one of the 25,073 fourth-ball completions and all their fifth-ball counterparts. The previous linear-in-$p$ fit had failed on a fifth ball with just one neighbor missing. The second table covers extra probability values between the endpoints.

| Table | Sufficient condition at degree five or six | Strict ratio bound |
|---|---|---:|
| weights0.tsv | $p\le L$ or $p\ge B$ | 0.950 |
| weights150.tsv | $p\le L+0.15(B-L)$ or $p\ge B-0.15(B-L)$ | 0.998 |

In both tables the order can depend on the mask. Degrees through four require no restriction on $p$. In the first table only 3,924 shapes need the band check, in the second only 3,837. The remaining shapes pass the global scalar test. The verifier checks all the listed orders by direct translation of the absent sites. These are parent inequalities. The children of these regions need not be parents from the same list.

### Extending a table to arbitrary omissions

There is an inexpensive way to handle **every** deletion mask, including ones outside the finite closure. Work below the graph root, where at least the back neighbor is absent. Discard the one degree-six template. For an actual missing set $s$, take

$$
\widetilde W(s)=\min\{W_T:T\subseteq s,\ T\text{ is an oriented nonroot template}\}.
$$

At least the template with just a missing back neighbor qualifies. Set $h=\sqrt{\widetilde W(s)p}$. Choose a minimizing template. Treat its extra neighbors, those absent in the actual mask, as already removed. For any order of the remaining neighbors, the actual child has every deletion of the corresponding template child. This holds because the template assumes a full fourth shell, the actual child agrees throughout the overlap after ordered deletions, and a missing neighbor stays missing. The child weight coefficient is therefore bounded above by the template coefficient. The argument works at a single node even with additional memory and arbitrary allowed choices of the newly exposed sites.

For each template and subset $Y$ of remaining neighbors, compute
$$
D(Y)=\operatorname{opt}_{a\in Y}
\left(W_{T(a,Y)}+D(Y\setminus\{a\})\right),\qquad D(\varnothing)=0 .
$$
Here $T(a,Y)$ is the recentered template with the center and all neighbors outside $Y$ removed. Use a maximum for a bound covering **every** order and a minimum for a bound allowing a choice. In the latter case this is an order rule for actual induced graphs. Reordering an already specified abstract tree need not preserve its transitions. The two Python checks reconstruct 25,072 templates, 269,890 nonempty subsets and 600,372 possible next moves using the explicit coordinate masks.

| Table | Order | Nodes excepted from the smaller bound | Smaller bound | All nodes |
|---|---|---|---:|---:|
| free-2000000.tsv | Any | $d=5$, $0.12<p<0.36$ | 0.984 | 1.093 |
| free2150000.tsv | Chosen | $d=5$, $0.14<p<0.34$ | 0.996 | 1.068 |
| robust-4.tsv | Any | $d=5$, $0.12<p<0.36$, at least 5 missing sites | 0.991 | 1.102 |
| robust7.tsv | Chosen | $d=5$, $0.12<p<0.36$, at least 8 missing sites | 0.989 | 1.100 |

Missing sites include the back neighbor. The last two rules give the full $\alpha_5$ allowance to templates with at most four or seven missing sites respectively. When the actual number is small, the minimizing template has at most that many missing sites too. For larger masks these rules use the cap $0.2$ in the two outer probability bands. The second rule uses $0.215$ there with its stated narrower exception. The unrestricted cap used for degree five is $0.2470880$.

### An induced region that breaks the initial fits

Take the full fourth ball with $(-1,0,0)$ removed. Add just the fifth-shell sites whose sorted absolute coordinates are $(0,2,3)$ or $(1,2,2)$. This gives 48 additional sites. Out of 32 collections of signed-permutation orbits, this one places the marginal near the high-cost part of $\alpha_5$. At the origin
$$p=\frac{22013577086353221319359209168833}{101549249205329233380573957942177}=0.216777349499\ldots .$$

For each subset $A$ of the five neighbors let $Z_A$ count independent sets after removing the origin and $A$. Then $p=Z_{\mathrm{all}}/(Z_\varnothing+Z_{\mathrm{all}})$ and each child marginal is $1-Z_{A\cup\{i\}}/Z_A$. For each order, add the five terms $\sqrt{p p_i W_{s_i}/W_s}$ rounded **down** to units of $10^{-12}$ by integer square root. The common exterior remains fixed for the whole calculation.

| Direct template table | Verified lower bound across all 120 orders |
|---|---:|
| weights0.tsv | 1.188295430355 |
| weights150.tsv | 1.082809076562 |
| free-2000000.tsv | 1.086312161025 |
| free2150000.tsv | 1.062038349877 |

These four failures concern the coefficients on the templates themselves. For the two free tables, separately minimizing over all admissible templates leaves the displayed bounds unchanged. The two robust rules above cover this example **for every exterior**, with no restriction on the true occupation probability. The any-order robust bound is below 0.991. The adaptive robust bound is below 0.989. The exceptions for larger holes remain. No impossibility for every square-root table on physical regions is inferred.

### A second attack and the final refit

A search over masks with five neighbors suggested trying deletion mask 1074272193. Its nine missing sites are
$$
\{(-1,0,0),(-2,0,0),(-1,-1,0),(-1,0,-1),(-1,0,1),(-1,1,0),
(0,-1,-1),(1,-1,0),(-1,-1,-1)\}.
$$
Again include the fourth shell. Add exactly the 24 fifth-shell sites with sorted absolute coordinates $(1,1,3)$. Recounting the 32 neighbor subsets gives
$$
p=\frac{26364562769255355500927}{117655051688274509302731}=0.224083559447\ldots .
$$
The ratio is at least **1.004817905262** for robust-4.tsv and **1.004112328621** for robust7.tsv in every order. This time the check explicitly minimizes over all contained deletion templates at the parent and each child. The same minimization also confirms the earlier two free-table failures. These are failures of specific weights on genuine physical regions.

The second example has only one missing third-shell site. For the last refit, give the unrestricted degree-five scalar cap to every template with few holes overall **or** few missing third-shell sites. Either condition is inherited by every subset of the deletion mask. Denote by $m$ the number of missing sites within three steps, and by $m_3$ the number exactly three steps away. The any-order and chosen-order fits have the following strict bounds.

| Coefficients | Order | Smaller bound | All rows | All four conditions required to escape the smaller bound |
|---|---|---:|---:|---|
| outer-1.tsv | Any | 0.9994 | 1.1108 | $d=5$, $0.12<p<0.36$, $m\ge5$, $m_3\ge2$ |
| outer2.tsv | Chosen | 0.991 | 1.101 | $d=5$, $0.12<p<0.36$, $m\ge8$, $m_3\ge3$ |

Both counterexamples are now covered for any exterior. As before the chosen-order result applies when the order is ours to choose on an actual graph. The smaller bounds are local claims and still leave a set of parent rows uncontrolled at a factor below one.

### A quantitative test for further progress

Let $K$ denote the number of exceptional parent rows on a length-$n$ path. Normalize the outgoing child weights to sum to one at each nonterminal node. The matrix with edge factors $p_i h_j/h_i$ is this transition matrix scaled by the one-step row ratios. Killing paths at leaves gives an upper bound $g^n\mathbb E[(b/g)^K]$ on the level sum, with $g,b$ the smaller and larger bounds of the chosen table and paths dying early contributing zero. This is a test of how often the exceptional states are visited, including their weights.

For example, the initial any-order table gives contraction if every long path has at most $n/7+O(1)$ exceptions uniformly, because $0.984^6\,1.093<1$. For the robust chosen-order rule a sufficient condition is $n/10+O(1)$ exceptions, since $0.989^9\,1.100<1$. For the final chosen-order rule the analogous condition is $n/12+O(1)$, by $0.991^{11}\,1.101<1$. The first graph-root step costs a bounded factor. On finite induced graphs at one, $p\ge1/65$ and $p\le1/2$, so the weights are uniformly comparable to a constant. Summing an exponential level bound controls the alternating response. These path frequencies are sufficient conditions, with no universal frequency bound proved here.

## What to test next

A direct next experiment is to run the adversary with radius four. Each ball then has 129 sites. The overlap is the inner ball of 63 plus 25 fourth-shell sites toward the preceding center, so each edge carries 88 bits and each node can choose 41. Both displayed contradictions would disappear. A new positive gap would close off that further relaxation. Decay of some chosen policies would leave all other choices open.

There is another route that uses more of the graph. For the last chosen-order table, focus on the exceptional five-child rows with several missing third-shell sites. Bound the growth of the weighted path sum using the **same induced exterior** at each split. A viable argument may have to track the distribution of repeated exceptions instead of trying to exclude them one at a time. The ratio bounds above quantify exactly how much compensation is needed.

## What is reproducible

Use a 64-bit GNU/Linux system, GNU C++17 with OpenMP, GMP and its C++ headers, Bash, GNU coreutils and Python 3.11 or later. Keep assertions enabled and use the specified floating-point flags. Allow about 10 GB RAM and 400 MB scratch disk. Run the following commands in this directory in a checkout of this repository. The script checks the hashes of the public generator and transfer code. It can also use a previously generated graph if GRAPH is its absolute path and its digest matches.

~~~sh
sha256sum -c SHA256SUMS
MODE=quick bash replay.sh ../..
OMP_NUM_THREADS=6 bash replay.sh ../..
~~~

| MODE | Work performed |
|---|---|
| quick | Check the recorded root fractions, replay physical routes and verify both positive and negative weight inequalities from the saved counts. It does not reconstruct the large trees. |
| strong | Rebuild A and run both odds and probability checks, including the gap above 0.064 |
| adaptive | Rebuild B with its history-dependent prices and run both arithmetic checks |
| finite | Rebuild A with finite stopping choices, check a new probability pair and certify actual finite endings |
| control | Check the local box for the constant 1.275 rule |
| trees | Run all four tree modes and check the new summaries and physical routes |
| regions | Recount the two shell families and partial shells, rebuild all eight coefficient tables, and repeat the integer checks |
| compile | Compile all primary programs without the expensive graph runs |
| all | Run the full suite, the default |

The complete graph and per-row comparisons are reconstructed in memory. The logs store output summaries. Graph construction and coefficient searches use floating point to choose candidates. The gap proof, extension checks, mask validation and acceptance of the weight tables use integer comparisons. On different compilers numerical proposal details can vary. The acceptance inequalities and explicit reproduction checks remain necessary.

The labelled transition graph is assembled from the public generator by compile.py. The first run used a reusable in-memory public graph. A later standalone rebuild of A gave the same population counts, narrower odds pair and slack. The second arithmetic method works with probabilities on a dyadic grid. The graph code is shared. These are internal checks with no outside review. The two termination comparisons use the same labelled constructor as the all-depth test. The separate path checker reconstructs the physical coordinates without the constructor. The short-memory tuning sweeps are exploratory and unnecessary for the proof.

The file local3.tsv has columns for the mask, occupied count, total count and a legacy weight. Its final column is unused here. The file counts5.tsv records the reduced mask and two counts. The two partial-shell tables have orbit selection, subset of the five neighbors and the remaining count with center removed. The files weights0.tsv and weights150.tsv contain the shape, weight, cap numerator over $10^7$ and order code. Read the latter in three-bit chunks, least significant first, indexing the six lexicographic neighbors starting at zero. All other coefficient tables contain just mask and positive weight. The order, when selectable, is recovered by the stated subset minimum. The orbit bits for the fifth shell correspond in order to 005, 014, 023, 113, 122. File names ending in a negative number in the other coefficient families denote the maximum over orders.

This note reports a computational counterexample and restricted positive results. It makes no claim about priority, a new lattice mixing endpoint, or nonuniqueness of the lattice Gibbs measure.

# Direct check of the three-step obstruction

At activity one, policy A has a root probability range of **at least 0.0660002** at every depth. For any $n\ge 1$, the same lower bound holds for two unpinned trees of height at most $n+9$ with identical paths through depth $n$ and identical masks at depths less than $n$. This test concerns rooted computation trees with a moving radius-three ball. It gives no counterexample for an induced subgraph of the cubic lattice.

## Reproduce the calculation

The checked run used GNU C++17, OpenMP and GMP on 64-bit GNU/Linux. Allow at least 5 GB of available RAM. The breadth-first traversal can take several minutes. Run from this directory with the repository path as the argument.

~~~sh
OMP_NUM_THREADS=5 bash replay.sh /path/to/cubic-hard-core
~~~

The script verifies the digest of `mixing/walks.cpp`, then extracts its word and labelled automaton construction through `complete_automaton()`. The checker requires no stored graph, quotient, vector, or table. It regenerates every comparison in memory. Keep assertions enabled. `audit.log` records standard output. Progress goes to standard error.

## Building the tree

Start with the raw label reached by symbol 0 after the empty word. Use walk memory 12 with the extra words, five specified orders and all frame signs. A state consists of a raw label and all 63 bits of its radius-three ball, with 1 denoting an available site. A word labels a path occurrence. Two paths reaching the same state still count as different occurrences when the graph is unfolded.

The 38 positions within distance three of the previous center are inherited. At the seed they are filled except for the previous center and its predecessor. The other 25 positions are chosen independently of the incoming history once the label is known. Every present first-shell neighbor must give a child. The back neighbor is absent, the center is present, and each chosen edge must be allowed by the walk automaton.

On a step from the current center to a child, delete the current center, its back neighbor and all first-shell neighbors earlier in the specified order. Translate the remaining bits into the child's frame on the entire intersection of the two balls. The constructor expresses child coordinates in the parent frame. The checker uses dot products with the public signed axes in the opposite direction and tests all 38 inherited positions for every edge, including sites never queried by a child.

### Reconstructing the choices

The implementation applies 62 simultaneous iterations directly to the 20,376,419 raw labels. Initialize odds and direction by $(R_i,v_i)=(0.3,1)$. Set

$$
D_i=\prod_{j\in C_i}(1+R_j),\quad
w_i=\frac{\sum_{j\in C_i}v_j}{1+D_i},\quad
\rho=\max_i w_i,\quad
(R_i',v_i')=(0.44R_i+0.56/D_i,w_i/\rho).
$$

Here $C_i$ consists of the legal outgoing edges. Retain the final $\rho$. For each entering site list geodesic three-symbol routes to that endpoint, grouped by first symbol. Skip a route if either of the first two edges is illegal. If no route remains, or any remaining final edge is illegal, the site is absent.

For every other site test a simultaneous deletion at the end of all remaining routes. In this test the deleted endpoints have odds and direction zero. Propagate changes from those endpoints to the current label, keeping unaffected children unchanged. At an affected ancestor use

$$
q=\prod_j\frac{1+R_j}{1+R_j'},\qquad
R'=qR,\qquad
\Delta v=\frac{(q-1)v+qR\sum_j\Delta v_j/\rho}{1+qR}.
$$

Omit the site if $\Delta v>1.540\log(1+(q-1)R/(1+R))$ at the current label. Test each site separately, then apply all decisions together. Floating-point scores only select the tree. The proof below checks the resulting tree directly.

| Quantity | Count |
|---|---:|
| Eligible sites over all nonempty labels | 392,562,542 |
| Chosen omissions | 4,363,196 |
| Reachable labelled masks | 58,227,567 |
| Verified directed edges | 209,920,789 |
| Checked inherited bits | 7,976,989,982 |

State lookup hashes the raw label and inherited mask. Every match requires exact equality of both the raw label and the complete mask. The probability tests use these **58,227,567 rows without compression**. Repeated child indices retain their multiplicities.

## Exact probability inequalities

Write $P_i(x)=A_i/(1+A_i)$ where $A_i=\prod_{j\in C_i}(1-x_j)$ for the children of row $i$ in the reconstructed graph. An early leaf has $P_i=1/2$. The map reverses order. We seek $P(U)<L$ and $P(L)>U$ componentwise, with $0\le L\le1$ and $0\le U\le1/2$. We need $L_i<U_i$ at the seed only.

Numerical iteration proposes midpoint and half-width vectors. Each step replaces the midpoint by a weighted average of its old value and the midpoint of the images, with weights 0.46 and 0.54. Multiply the half-width of the images by a common factor chosen to restore the requested opening at the seed after subtracting $2\cdot10^{-10}$ from each half-width. This step allows forced states to have reversed endpoints.

For $S=10^{14}$ let $l_i=SL_i$ and $u_i=SU_i$ be integers. For every row of degree $d$, GMP checks both inequalities by exact multiplication and subtraction, with no intermediate rounding.

$$
l_iS^d-(S-l_i)\prod_{j\in C_i}(S-u_j)>0,\qquad
(S-u_i)\prod_{j\in C_i}(S-l_j)-u_iS^d>0 .
$$

The reported slack is the minimum of both differences over all rows after division by $S^d$ and rounding down. The checker also requires the rounded result to be at least 24,867. Thus for $\epsilon=24867/10^{14}$ each row satisfies

$$
L_i-(1-L_i)A_i(U)\ge\epsilon,\qquad (1-U_i)A_i(L)-U_i\ge\epsilon.
$$

Dividing each difference by $1+A_i$, which is at most 2, gives $L_i-P_i(U)\ge\epsilon/2$ and $P_i(L)-U_i\ge\epsilon/2$.

The least scaled slack was 24,867. There were 57,933,256 rows with $L_i<U_i$. The root numerators were $l_0=20741436144743$ and $u_0=27341456144743$. Thus

$$
U_0-L_0=\frac{6600020000000}{10^{14}}=0.0660002>0.066.
$$

At a cut compare vacant vertices with free leaves, giving probabilities 0 and $1/2$. The first vector lies below $L$ and the second above $U$. Each application of $P$ exchanges the two bounds. Hence the absolute difference at the root is at least $U_0-L_0$ at every depth. Replacing the free leaves by forced occupied vertices gives the same lower bound.

## Unpinned finite endings

At any occurrence stop by setting all 25 new positions to zero there and at every descendant. Keep the 38 inherited sites unchanged. At every surviving step the stopped mask is a subset of the ordinary mask on that path, since the deletion set and translation agree. Thus each retained edge is allowed, and the number of available sites strictly decreases because the center is deleted. A short separate check gives a uniform height bound of **six edges**. Run `python3 height.py` to enumerate every path from the 37 sites of the full overlap excluding the back neighbor. It uses fixed physical coordinates, tries all five starting symbols and ignores forbidden words. This enlarged initial mask and relaxed label test can only add paths. The search has 25, 24, 23, 26 and 25 paths of length six for the respective starting symbols. None extends to length seven. The full graph calculation computes the actual maximum independently.

The stopped recursion is cached by the inherited mask and final symbol with full key comparison. These determine all retained edges and projections under stopping. At each recursion step use the upper bounds of the children for a lower bound on the parent, and the lower bounds for an upper bound. Given integer child numerators $x_j$ and $B=\prod_j(S-x_j)$, GMP evaluates $SB/(S^d+B)$, rounding down for a lower bound and up for an upper bound. Each bound uses one division.

For each ordinary labelled mask let $h$ be a lower bound on an attainable high probability and $b$ an upper bound on an attainable low probability. Initially both refer to the stopped ending. Update both vectors simultaneously from their old values.

$$
h\gets\max(h,\lfloor P(b)\rfloor_S),\qquad
b\gets\min(b,\lceil P(h)\rceil_S).
$$

Here $h,b$ use probability units and the rounding grid has spacing $1/S$. Each simultaneous update either keeps an attainable comparison or adds one ordinary step above the chosen child endings. Every child preserves its inherited sites, so the choices can be made independently at separate occurrences. A row is covered when $h_i\ge U_i$ and $b_i\le L_i$.

The checker evaluated 3,223,230 distinct stopped subproblems. Their maximum height was 6. The margin in the table is the minimum of $S(h_i-U_i)$ and $S(L_i-b_i)$ over all rows.

| Extra ordinary steps | Uncovered rows | Minimum margin |
|---:|---:|---:|
| 0 | 57,933,256 | -24,225,735,629,678 |
| 1 | 51,973 | -3,095,297,314,185 |
| 2 | 56 | -445,238,207,239 |
| 3 | 0 | 20,000 |

The checker requires a final margin of at least 20,000 grid units and a height bound of at most nine edges. All comparisons are therefore attainable by unpinned continuations of height at most **9**.

For any $n\ge1$, keep the ordinary tree at depths less than $n$. The two trees have height at most $n+9$. They have identical masks at depths less than $n$ and identical paths through depth $n$. At depth $n$ choose all high endings in one tree and all low endings in the other. The same alternating comparison proves the root gap. All vertices have activity one and all leaves are free.

## Stronger root response from the raw margin

Apply the [finite response proof](../finite/README.md) to the rows here, using singleton classes. It requires the row margin, the attainable endings at each occurrence and the width at the root. The margin for the log-message argument is the cross-product margin $\delta=24867/10^{14}$ above, before division by $1+A_i$. The completion margin $20000/10^{14}$ has a different role. Set $d=1/4100000000$ and $r=1/2250$. Then
$$
d<\delta/(1+\delta),\quad d/2>4r^3/3,\quad
d/2+\tfrac23 V^3-2r^2 V>\tfrac23(V-r)^2(V+2r).
$$
The root log-message width exceeds $0.0869$. The same bracketing and rounding argument, now with $\gamma=1+2r^2=1+1/2531250$, proves that for each $n\ge1$ **one finite unpinned tree** of height at most $n+9$ has
$$
D_k>0.0348\,\gamma^k\quad (1\le k\le n),\qquad
A_{\rm root}>\max\left\{0.00696\sum_{k=1}^n\gamma^k,\ 0.00224(n-1)^{3/2}\right\}.
$$
Here $D_k$ is the sum of strict-ancestor probability products at level $k$ and $A_i=p_i(1+\sum_j A_j)$. This response claim uses one choice of endings. The probability gap compares two choices. [bounds.py](bounds.py) checks the input constants and the final inequalities with rational arithmetic.

The first run ended for lack of memory after checking the probability gap. A fresh standalone run completed the whole construction including the finite comparisons. The final script also checks the recorded thresholds for the height, completion margin and response constants. These summary guards were checked against the successful run. The full traversal uses the same walk generator as the earlier proof and an independently written graph constructor and arithmetic checker.

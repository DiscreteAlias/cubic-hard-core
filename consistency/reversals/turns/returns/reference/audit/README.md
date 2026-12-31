# A direct bracket for the full walk

At unit activity take the full memory-ten walk, with the exact reference occupations and the event $E_{9,6}$. The infimum of the all-length first-completion factors on this tree satisfies
$$
1.00003985 \ \le\ \inf_{0<\inf h\le\sup h<\infty}
\sup_s\frac{Rh(s)}{h(s)}
\ \le\ 1.00003986 .
$$
The lower bound permits arbitrary history dependence and survives the removal of any fixed number of initial levels. It only needs one active start with its entire descendant tree. The upper bound uses a single function of the row. A separate transition check verifies the longer-memory comparison at the same reference occupations. Neither bound determines the return factor for actual physical occupations.

## Local solution

The [row tests](rows.hpp) regenerate the dyadic proposals $a,d$ with denominators $B=2^{58}$ and $H=2^{48}$. Of 359,225 rows, 359,219 have $1/25\le d_i\le1$. Freeze the remaining rows at $1/2$ for leaves and $1/3$ for singletons with a leaf child. Their dyadic errors are at most $5/B$. On active rows the occupation proposals lie between $1/40$ and $1/2$ and direct outward multiplication gives
$$
\left|(1-a_i)\left(1+\prod_{i\to j}(1-a_j)\right)-1\right|\le7/B,
$$
using exact frozen children. Put $A_{ij}=a_i\mathbf1_{i\to j}$ on active rows and use the norm $\max_i |z_i|/d_i$. The checks give $\|A\|\le u=1+598\cdot10^{-9}$ and $A^k(d_b e_b)\ge0.0015d$ for $b=30521$, $k=10,11$. Subtract this common column mass before bounding the absolute row sums of $(A^{10}-A^{11})/2$. Its norm is at most $u^{11}-0.0015$. Averaging the geometric sums of $-A$ of lengths 10 and 11 therefore bounds $\|(I+A)^{-1}\|$ by $11u^{10}/(1-u^{11}+0.0015)<7500$.

In coordinates $t=-\log(1-p)$ let $\bar t=-\log(1-a)$ and $F_i(t)=\log(1+\exp(-\sum_{i\to j}t_j))$. The maximum coordinate residual is at most $e=7/(B-7)$. The map $t\mapsto t-(I+A)^{-1}(t-F(t))$ moves the center by at most $7500\cdot25e<10^{-11}/2$. On each ball of radius $r=10^{-11},10^{-9}$ the nonzero entries of $-F'$ differ relatively from $A$ by at most $(5r+40e)/(1-5r)$. Indeed the output occupancy at the center differs by at most $e$, and its logarithm is 1-Lipschitz in the child sum. The [rational checks](scalars.py) bound the map's derivative norm by $1/1000$ on both balls. Thus the fixed point in the smaller ball is the same solution certified in the larger one. Use $a_i\pm \lceil B/10^{11}\rceil/B$ to enclose every reference occupation, including the frozen ones.

## Block comparison at all lengths

The [block checker](blocks.cpp) lists the actual lattice endpoints of every pair of edges. For each endpoint it checks adjacency to all other present arms and verifies that every such arm offers the endpoint. It counts paths and distinct endpoints separately. Apply the source test (nonzero incoming symbol, four children, at least nine paths and six endpoints) and the arm test (turn, degree at most three, and at degree three no symbol 0 after 1 and no symbol 3 after 3). This gives 56,757 sources, 64,571 first edges and 104,539 qualifying ordered pairs.

Whenever the selected first edge can start a qualifying pair, take a second edge and end the block. Otherwise end after the first edge. The interior arm has at most three children, so it cannot start a pair. Every completion is at the end of exactly one block. Give each block the product of the reference occupations of its strict ancestors within the block. Let $K$ sum the contributions of blocks without a completion and $C$ those with a completion, including their terminal test function. Then
$$
R=\sum_{j\ge0}K^j C.
$$

Start each test at the integer vector $64Hd$. Iterate $K$ or $K+C/\eta$ in the indicated direction, rounding the discounted sum of completed exits at each arm, then each multiplication by an occupancy endpoint, outwards to integers. After each upper iteration keep at least $1+\deg(i)$ in every row. In the last step compare the rounded output **before** this minimum with the input of that step.

| Operator | Last iteration | Ratio checked on every positive input |
|---|---:|---:|
| $K$ | 24 | $\le0.98478326041737$ |
| $K+C/1.00003985$ | 36 | $\ge1.00000000000389$ |
| $K+C/1.00003986$ | 36 | $\le0.99999999994099$ |

The upper inputs are strictly positive. The lower input is positive on every active row and the lower inequality is automatic at zeros. All inputs and outputs are at most $2^{56}$. There are at most five initial edges and at most three exits on each paired arm. The products for multiplying sums by scaled occupations are below $2^{120}$, and the ratio tests use 128-bit intermediates with explicit checks before narrowing.

The first line implies $K^j\to0$ in operator norm. Thus $(I-K)^{-1}=\sum_{j\ge0}K^j$ is positive. Applying it to $C h/\eta\ge (I-K)h$ gives $Rh\ge\eta h$ for the lower input, and likewise with both inequalities reversed for the upper input. If a uniformly positive bounded history weight $f$ had $Rf\le\theta f$ for $\theta<1.00003985$, comparison with $h\le M f$ would give
$$
(1.00003985)^j h(s)\le R^j h(s)\le M\theta^j f(s)
$$
at an active start $s$, a contradiction. The row-ratio test gives each active row an active child and row zero is active, providing arbitrarily deep starts.

## Longer memory

The [transition check](joint.cpp) uses the raw compiler as a source of labeled transitions. The word of each raw state is read before suffix completion. A label starts with a marker bit, then uses three bits per symbol. State 1 has label 0. For each surviving edge, append its letter to the old word. The target label must be a nonempty suffix of that result. The suffix need not be the longest one for this proof.

For a rejection, put the rejected endpoint in the current frame. Move it backwards through the word, using the first letter as context. At each move the endpoint must already have been deleted if it equals the old origin, the back neighbor or a neighbor earlier in the order. If the word starts with 1, that symbol was a real move since the initial symbol is 0. It came last in every order. In that frame the old vertex and all its neighbors other than the selected vertex have therefore been deleted. These tests find a witness for every rejection. Induction from the initial label proves that every physical path survives.

The check covers 28,413,396 rejections and 73,468,694 suffix edges over all nonempty raw labels. Starting at raw state 1 and memory-ten row 0 reaches 16,056,464 raw states. Every one of their 57,267,004 surviving edges projects to a memory-ten edge with the same symbol. The projected row agrees on every revisit. Intersecting the reachable raw walk with the memory-ten walk deletes no additional edges.

Let $P_z$ be the reference occupation at the projected row, and $T f(z)=P_z\sum_{z\to u} f(u)$ on this reachable graph. Recreate the integer weight $W$ from the original one-step comparison. With $i$ the projection of $z$, set $q_z=(\lceil2^{31}a_i\rceil+5)/2^{31}$, start at $\max(10^6,Hd_i)$, and perform 31 simultaneous updates $w(z)\leftarrow \max(10^6,\lceil q_z\sum_{z\to u} w(u)\rceil)$. This yields $10^6\le W\le4H$.

The original outward check gives $TW\le0.99744247 W$. Using the smaller occupation enclosure on the same $W$ gives
$$
TW\le c W,\qquad c=0.99744245333.
$$
The check rounds the product up to a whole unit and the quotient up to a multiple of $10^{-11}$. After a first root edge every physical recursion tree embeds in the unfolding, so this estimate applies with the reference occupations. Giving each edge mass $P_z W(u)/(c W(z))$ and using the prefix-free first returns yields the all-length factor $c^2=0.9948914477049692280889$. The log cost satisfies $-\log c\ge1-c+(1-c)^2/2>0.0025608$.

For a lower bound on the **full reachable joint graph**, take $V=W\mathbf1_{\{W>10^8\}}$. It is positive on 15,992,801 rows. Rounding the multiplication by the lower occupancy endpoint down to a whole unit and each ratio down to a multiple of $10^{-11}$ gives $TV\ge0.99744216872 V$. The inequality at a zero of $V$ is automatic. The same iteration argument as above bounds the optimal one-step factor even with bounded uniformly positive history weights,
$$
0.99744216872\le \inf_f\sup_z\frac{Tf(z)}{f(z)}\le0.99744245333 .
$$
The lower bound need not survive deleting more edges in a physical region.

## A physical conflict within three edges

Take the finite induced box $[-5,5]^3$ and start with the edge $(-1,0,0)\to(0,0,0)$ first in the root order. Use the identity frame and follow the symbols `0001200344`. The [explicit deletion replay](corner.py) reaches row 61 at $(-1,0,-1)$, with frame $(-X,-Y,Z)$ and incoming symbol 4. Through two more levels the physical continuation agrees with every exit of the full walk. In the prescribed order its arms are $0,4,2,1$ with masks $31,31,11,27$ respectively. There are 17 paths to 12 sites. Both $21$ and $23$ qualify for $E_{9,6}$.

The separate branch $032$ leads through rows 99438, 99595 and 99633. Its steps in the source frame are $+X,+Z,-X$, ending at the missing arm $+Z$. That vertex is the deleted root. More generally, the mask of row 61 alone excludes it, and later deletions cannot restore it. Thus this source has a realizable two-level continuation and an impossible three-level continuation.

## Replay

The inputs are the canonical memory-ten table and the memory-twelve compiler source. With GNU C++17, Python 3.11 or later, Bash and GNU core utilities, run the following from this directory with paths to the two inputs. Allow 2 GiB of memory.

~~~sh
bash replay.sh /path/to/walk.txt /path/to/mixing/walks.cpp
~~~

Compare standard output with the [recorded output](verified.log). The raw compiler sends its own counts to standard error. The proof uses the proposed graph after checking every transition, independently of which forbidden words the compiler chose to include.

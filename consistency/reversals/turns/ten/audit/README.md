# A second check of the nine-path inequalities

The [endpoint sweep](endpoints.cpp) checks the nine-path part of [inequality (2)](../README.md#one-weight-for-all-the-tests) on the final intercepts. It takes the [catalog geometry and source bounds](../README.md#separate-check-of-geometry-and-counts) as given. The walk, geometry, earlier block tests and entropy argument remain separate inputs to the theorem.

The sweep scans all slopes and evaluates the two endpoints of each parent cell together, directly at $\rho=0.999850$ with $B=10^8$. It shares no verifier code with the fit. The [recorded run](verified.log) covers 241,181,776 compatible row and mask pairs and 297,476,004 parent cells.

The least margin after reserves is $412789436/(16B^2)$ at zero-based row 32154, group 175 and cell $[357/200,358/200]$, using slope zero. A [separate check](cell.py) with arbitrary-precision integers recovers that margin. Raising the parent reserve from $700/B$ to $701/B$ fails on this cell by $1187210564/(16B^2)$, even after testing all 50 slopes. This measures the slack of the endpoint test.

## Integer bounds

Write $x_j=j/200$, $P(x)=1/(1+e^x)$ and $T(x)=\log(1+e^{-x})$. The [mesh calculation](mesh.py) encloses $e^x$ by a positive series through term 43 with at most a tenth of that term left over. It uses
$$
T(x)=2\operatorname{atanh}\big(1/(1+2e^x)\big).
$$
The argument is at most $1/3$, so after power 41 the tail is at most $9/(4\cdot43\cdot3^{43})$. Rounding outwards at scale $2^{100}$ gives the same integers $p_j\ge BP(x_j)$ and $t_j\le BT(x_j)\le t_j+1$ at all 695 nodes.

Each walk edge is indexed by its successor's incoming symbol. For the four required arms the checker tests both presence and inclusion of the prescribed exits. This distinguishes leaves from missing arms. It rounds the source index down to one of $161,175,189,205,222$ and ignores optional arm cutoffs.

Every terminal has $1/33\le p\le1/2$, so $0.03< -\log(1-p)\le\log2<0.693148$. In particular the five-exit range is covered through node 694 and the source range through node 555.

Use units of $1/(16B)$ for heights. For each nonempty arm with $d$ exits and each cell from node $6d$ to $\min(139d,694)$, choose one common terminal slope $k/16$, $-18\le k\le52$, minimizing the sum of flag-zero lines at the midpoint. A common line bounds the sum for every allocation of terminal messages with that total. Let $A_j$ be the largest of zero and the incident lines at node $j$. For each $-37\le a\le12$ take the maximum over nodes of
$$
\left\lceil p_j A_j/B\right\rceil + 16\cdot750 + a t_j + \max(0,a).
$$
At a leaf use just $a t_0+\max(0,a)$. These bound the arm contribution plus $a/16$ times its message, with interpolation justified below.

For each row, index group and $a$, let $C_a$ maximize the sum of the four bounds over compatible masks. Subtracting $aBx_j$ cancels the message term at total $x_j$. For raw integer parent intercepts $d_{fk}$, put
$$
L_j=\min_{f,k}\{16d_{fk}+kt_j+\min(0,k)\},\qquad
G_j(a)=99985000 L_j - 16B\cdot700 - p_j\max(0,C_a-aBx_j).
$$
For every cell from the group start through node 555 require
$$
\max_a\min\{G_j(a),G_{j+1}(a)\}\ge0.
$$
Thus a **single** slope works at both endpoints against all five flags and all 71 parent lines.

On a cell the excess above the chord is at most $K/(8\cdot200^2)$ if the second derivative is at least $-K$ and derivative jumps are upwards. For a positive part times $P$, the jumps are upwards and $P''\ge0$. Using $|P'|=T''\le1/4$ gives $K=(2\cdot52+37)/64$ for the arm upper bound and $K=(2\cdot37+52)/64$ for the parent excess against any fixed parent line. The reserves $750/B$ and $700/B$ exceed the respective losses. This proves the inequality throughout each cell.

The input check $|d_{fk}|\le2B$ bounds an arm line by $341B$ in scaled units, even at node 694. Encoding the midpoint tie-break multiplies by 128 and adds at most 70. Each arm bound has magnitude below $180B$, each parent upper line below $823B$ and $|L_j|<70B$. Thus $|G_j(a)|<483B^2<2^{63}$. Empty groups never enter arithmetic.

## Replay

From this directory use a little-endian machine with GNU C++17, OpenMP, Bash, GNU core utilities and Python 3.11 or later. Allow 2 GiB of RAM. Supply the canonical walk and the table exported by the [main replay](../README.md#replay).

~~~sh
bash replay.sh walk.txt ten.bin
~~~

Optional third and fourth arguments specify saved grid and catalog files. The script checks their digests and compares the grid byte for byte with the independent calculation.

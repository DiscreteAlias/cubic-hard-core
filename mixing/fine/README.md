# A finer mesh for the last activity interval

The hard-core model on arbitrary finite induced regions of the cubic lattice has strong spatial mixing for every uniform activity $0\le\lambda\le0.9785564$, including arbitrary common pins. Use the [original four bands](../README.md) and the [extension through 0.9784](../extension/README.md), then the following two steps.

| Step | Interval | Verification |
|---|---|---|
| Direct | $[0.9784,0.97855]$ | [All 4,749,044 rows](result.log), [strict reload](strict.log), [separate implementation](independent.log) |
| Scalar | $[0.97855,0.9785564]$ | [1,303 rational cell bounds](scalar.log) |

Both intervals include their endpoints. The proof does not assume monotonicity of SSM in the activity. It does not reach one.

## Direct band

Keep the [walk graph, positive-band slopes and proof](../CHECKER.md). The [search](search.log) uses 256 samples in place of 160 and 30 iterations. The checker uses $h=1/2000$ in place of $1/1000$. Its input ceiling is raised to the direct endpoint. The lower and upper grid guards are scaled to indices 60 and 1366, preserving $[0.030,0.683]$ as the enclosing interval. Only the positive-activity build is used. The [actual grid](grid.log) starts at indices $1364,803,446,237,123,63$ for degrees zero through five and ends at 1365.

Both $10^8$ and the slope step numerator $17{,}000{,}000$ are divisible by 2000. The range, curvature and overflow arguments of the original checker are unchanged. At scale $S^2=10^{16}$, the exact padding is

$$
S^2(10^{-6}+180h^2/8)+52S=71{,}450{,}000{,}000.
$$

Thus the chord reserve after rounding is $6.625\cdot10^{-6}$ and every nonempty row has slack at least $10^{-6}$ after interpolation. The leaf lower bound is $10^{-6}$. The same argument for full and proper subsets covers arbitrary omissions. The [repair log](verify.log) starts with 473,266 failed rows. The eighth check of the active set found none and a complete read-only pass followed. A strict check reloaded the saved table without repairs.

The [separate row checker](../audit/direct/README.md) uses an independently rounded grid, checks all parent lines and reconstructs proper-subset costs by sorting. For this band we require chord slack $6.80\cdot10^{-6}$. It verified 10,589,385,639 cells and 6,739,069 two-line overlaps. The mesh leaves all endpoint differences below $27ST$ in magnitude for $T=10^9$ and the products below $7.3\cdot10^{36}$, within signed 128 bits. The replay regenerates the header in a fresh directory and verifies its band numerators at compile time.

| Data | SHA-256 for the reported run |
|---|---|
| Memory 12, extra words | `164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246` |
| Table, 607,877,632 bytes on little-endian x86-64 | `5102e5dc7ebc786606d7a6e9b8b1c56adea9c1834b8df6c26a02a2bc32f8d3ff` |

The graph is fixed. A different floating-point proposal is acceptable if both exact checks pass. Higher proposed endpoints of 0.97865 and 0.97870 did not pass their initial checks on this mesh. Those repair runs were stopped. This concerns two proposals only.

A separate [search](trial65-search.log) on $[0.97855,0.97865]$ used the same 256-sample generator and 30 iterations. With the very same proposal on a finer checker mesh of $1/4000$, [40 repair rounds and a full pass](trial65-check.log) left **56,563 failing rows**. The first reported crossing failure was row 28 at right index 1175. The unsuccessful run used the positive branch with ceiling 97870000 and grid guards 120 and 2732. Its endpoints as checker inputs were 97855000 and 97865000. The unrepaired proposal's SHA-256 was `9bda219cf184f17b08ffea127c697e170e0f3c1605aa934f7d3d257769b32416`. These diagnostics provide a starting point for a longer repair attempt. They give no upper bound on mixing or on the method.

## Scalar implication

Use the [selected-chord argument](../audit/scalar/scalar.md#transfer-to-larger-activities) with

$$
L=0.9784,\quad U=0.97855,\quad V=0.9785564,\quad
D=3.74,\qquad J_i(t)=H_i(\min(t,\log(1+U)))+13.58\cdot10^{-6}t .
$$

Here $H_i$ is the minimum of the certified affine lines. The scalar check verifies $U(1+U)^5>L(1+V)^5$ and $V<U(1+U/(1+V)^5)$. Thus each nonempty parent with activity in $[U,V]$ is uncapped and in the tested range. Capping children maps them into the direct domain. A simultaneous slope bound on their capped weights costs at most $Dp(t)(V-U)/U$ beyond the selected $W_k(t)$ of the direct check. This follows from the sum of capped child messages lying between $\log(L/(e^t-1))$ and $\log(U/(e^t-1))+(V-U)/U$, with the negative-slope correction already included.

On a cell $[x,x+h]$ use $0<a\le p(x)\le p(x+h)\le b$ and $(e^x-1)e^Q\ge V$, $Q\ge0$. A selected line has value at most four at one endpoint. Since the derivative of $\log(U/(e^t-1))$ is $-1/p(t)$, the curvature bound from the selected line and the ordinary coefficient bound give

$$
W_k''\ge-C,\qquad C=(1-a)\min\left\{\max(21,20+D(Q+1/a)),\frac{4+(1+h)D}{a}\right\}.
$$

In units of $10^{-6}$ the slack in $J_i(t)-p(t)\sum_j J_j(t_j)$ is therefore at least

$$
\frac{212-C}{32}-10^6 Db\frac{V-U}{U}+13.58(x-bQ)>0.013 .
$$

[The scalar code](scalar.py) checks this for $x=j/2000$ from $j=63$ through 1365. It checks the lower feasible message against $63/2000$ and $\log(1+U)$ against $1366/2000$. The final cell is extra. Only cells used by a row need the chord comparison. Alternating exponential sums through degrees 12 and 13 enclose the probabilities. A positive exponential sum and the odd series for twice the inverse hyperbolic tangent after division by powers of two give $Q$ with an upper geometric tail. The worst index is 544.

Leaf weights are at least $10^{-6}$. The direct domain lower bound and concavity give $10^{-6}\le J_i<5$ after capping and correction. Using [the interpolation argument](../audit/scalar/scalar.md#uniform-strong-spatial-mixing) with $\eta=13\cdot10^{-9}$ gives contraction by $1-\eta/5$ below the first edge. This proves the scalar interval with uniform exponential constants.

## Reproduce

From the repository root first cover the earlier bands, then the new band.

~~~sh
python3 verify.py mixing
OMP_NUM_THREADS=5 bash mixing/extension/replay.sh
OMP_NUM_THREADS=5 bash mixing/fine/replay.sh
~~~

Use GNU C++17 with OpenMP, GMP, Bash, GNU core utilities and Python 3.11 or later. Allow about 4 GiB of RAM and 1 GiB of working space for the last command. The large tables are regenerated. Optional absolute paths `GRAPH` and `CERT` supply a previously generated graph and table. Set `SAVE` to a new absolute filename to retain a generated table. Mode `quick` checks the pinned input sources and scalar calculation only. Mode `compile` also builds both checkers and verifies the independent grid bounds.

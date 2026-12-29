# Extending the uniform activity interval

The [first four certificates](../README.md#reproduce-the-certificate) reach $0.97770048$. The same memory-12 graph with 4,749,044 rows gives two further, overlapping certificates. A scalar argument extends a verified upper endpoint by just over $0.000021$. The combined result is strong spatial mixing for **every** uniform activity $0\le\lambda\le0.9784215$ on all finite induced cubic regions with arbitrary common pins. No monotonicity in the activity is assumed.

## Direct computation

The endpoints below are exact. The larger new interval contains the smaller one. Neither uses extrapolation from a single activity.

| Lower endpoint | Upper endpoint | Search steps | Rows failing the final pass | Record |
|---:|---:|---:|---:|---|
| 0.97770048 | 0.9782 | 28 | 0 | [search](s82.log), [repairs](v82.log), [result](r82.log) |
| 0.97770048 | 0.9784 | 28 | 0 | [search](s84.log), [repairs](v84.log), [result](r84.log) |

The graph digest, slope set, intercept range, leaf, full and proper-subset tests, chord checks and final integer pass are those of the [original checker](../CHECKER.md). Only the guard on the largest allowed input activity needs widening. The replay retains the checks on the grid endpoint at 683 thousandths and the upper grid probability at $1/2$. The initial 0.9782 run used the [slab verifier](../../consistency/aggregate/README.md#scope-and-arithmetic) whose looser grid guards have no effect here, since $\log(1+0.9784)<0.683<\log 2$. In the 0.9784 run the high input guard allowed up to 0.9785. The replay allows only the largest direct endpoint listed above.

An exploratory search to 0.979 was stopped before certification. A different candidate on $[0.9782,0.9785]$ failed 3,756,409 rows in its initial test. That repair attempt was stopped. These experiments place no upper bound on the range of mixing or the attainable certificate.

## A scalar extension using the selected endpoint of each chord

Apply the argument with any row of the following table. The first two numerical columns give an already verified direct band. The third is the conclusion.

| $L$ | $U$ | $V$ |
|---:|---:|---:|
| 0.972 | 0.97770048 | 0.977722 |
| 0.97770048 | 0.9782 | 0.9782215 |
| 0.97770048 | 0.9784 | 0.9784215 |

Use the notation of [the checker](../CHECKER.md#what-one-row-proves). Let $D=3.74$, $\alpha=51.1\cdot10^{-6}$, $\beta=3.15\cdot10^{-6}$ and $\Delta=(V-U)/U$. For each attainable message at $\lambda\in[U,V]$ use the weight

$$
J_i(t)=H_i\big(\min(t,\log(1+U))\big)+\alpha t+\beta .
$$

Leaves have weight at least $10^{-6}$ by the original leaf test at $U$. For a nonempty row with $m\le5$ retained children let $s$ be the sum of their true messages and $s'$ the sum with each capped at $\log(1+U)$. The inequalities $U((1+U)/(1+V))^5>L$ and $V/(1+U/(1+V)^5)<U$ are checked directly. Every child has odds at least $U/(1+V)^5$. Hence

$$
L/(1+U)^m\le U/(1+V)^m\le e^t-1=\lambda e^{-s}\le V/(1+U/(1+V)^5)<U.
$$

The parent is uncapped and lies inside the covered range for its row. The proper-subset test may use a larger size bound, which only widens the range. Capping costs at most $5\log((1+V)/(1+U))$ in $s$. Thus

$$
\log\frac{L}{e^t-1}\le s'\le s_U(t)+\Delta,\qquad
s_U(t)=\log\frac{U}{e^t-1}.
$$

The lower bound uses the first checked inequality and the upper one uses $\log(V/U)\le\Delta$. For every slope $b_k$ the contribution $p(t)\sum_j H_j(\min(t_j,\log(1+U)))$ is therefore at most $W_k(t)+Dp(t)\Delta$ with $W_k(t)=p(t)(A_k+b_k s_U(t))$. For negative slopes the original $A_k$ already contains the necessary upward correction.

Consider one mesh cell $[x,y]$ with $h=y-x=0.001$. Choose $0<a\le p(x)\le p(y)\le b$ and $Q\ge0$ with $e^Q(e^x-1)\ge V$. Then $s\le Q$. On this cell the original integer comparison, after allowing for the rounded endpoints, provides at each position a selected line whose chord lies below the chord of $H_i$ by at least

$$
10^{-6}+180h^2/8=188/(8\cdot10^6).
$$

The line may differ on the left and right portions of the cell. The [integer crossing test](../CHECKER.md#certification-between-grid-points) is exactly the condition for their portions to cover the cell. Crucially each such line was selected at one of its own endpoints $z$ and has $W_k(z)\le H_i(z)\le4$. Since $|s_U'|=1/p\le1/a$, this gives $A_k+b_ks_U(t)\le(4+Dh)/a$ everywhere in the cell. Combining this with the ordinary coefficient bound yields

$$
W_k''=-(1-p)\big(A_k+b_k(s_U+1/p)\big)\ge-C,\quad
C=(1-a)\min\left\{21+D(4+1/a),\frac{4+1.001D}{a}\right\}.
$$

The selected line lies below its chord plus $Ch^2/8$, and $H_i$ is concave. The added affine part of the weight contributes at least $\alpha(x-bQ)+\beta(1-5b)$ to the slack. Therefore

$$
J_i(t)-p(t)\sum_j J_j(t_j)
\ \ge\ \frac{188-C}{8\cdot10^6}-Db\Delta
+\alpha(x-bQ)+\beta(1-5b)>6\cdot10^{-8}.
$$

Two rational calculations check the last inequality on every cell $x=j/1000$ for $30\le j\le682$. [The first](extension_check.py) bounds probabilities by alternating Taylor sums and the log by the odd series for twice the inverse hyperbolic tangent. [The second](affine.py) bounds exponentials by positive series with a geometric tail and certifies $Q$ by multiplication. They agree on the worst cell $j=30$. These are checks of the scalar implication given the integer certificate.

Induction gives $6\cdot10^{-8}\le J_i(t)<5$ on actual messages. Hence each normalized level contracts by a factor at most $1-6\cdot10^{-8}/5$ below the first graph edge. The [actual-path argument](../../consistency/physical/response.md#passing-between-the-conditions) gives uniform strong spatial mixing throughout the extension. This step uses only true messages and does not require concavity of the capped weight.

## Reproduce

Use a 64-bit Linux system with Bash, GNU C++17, OpenMP, GMP development headers, GNU core utilities and Python 3.11 or later. From repository root run the original four intervals and the largest extension.

~~~sh
python3 verify.py mixing
OMP_NUM_THREADS=6 bash mixing/extension/replay.sh
~~~

The second command also checks the scalar inequalities. Use its mode **quick** to check only the scalar calculations and file digests. Modes **82**, **84** and **all** run the smaller direct certificate, the larger one or both. The default is **84**. Allow about 4 GiB of RAM and 300 MiB of working space. The numerical search may depend on the processor. Acceptance requires every row to pass the final read-only integer check. An optional absolute path in GRAPH supplies the memory-12 graph, checked by digest. Set CERT_DIR to a fresh absolute directory to retain the final tables and recheck each with repairs disabled. Allow an additional 608 MB per table.

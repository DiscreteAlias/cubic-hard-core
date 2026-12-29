# Integer verification of the contraction

The graph generator supplies one finite matrix of allowed children per run. This note explains the certificate conditional on that matrix. The accompanying walk argument establishes why the matrix covers the lattice recursion. The verifier treats each row as a multiset, so repeated children contribute separately.

## Reproduction

Use a 64-bit Linux system with Bash, GNU C++17, OpenMP, and the GMP C++ development libraries. Run from the source directory.

```bash
OMP_NUM_THREADS=4 bash replay.sh
```

The script builds the walk generator and two versions of the solver and verifier. It streams the numerical candidate to the verifier. A successful run prints one `VERIFIED` line per interval. The default run keeps the tables in memory. To save each final integer certificate, use a fresh directory with about 630 MB available in addition to the space for the graph files.

```bash
CERT_DIR=certificates OMP_NUM_THREADS=4 bash replay.sh
```

If the graph files already exist, set `GRAPH_DIR` to their directory. Use this option only with graphs generated and validated separately. The script compares both the SHA-256 digest and the number of states with the reference run. The default run rebuilds the graphs.

| Graph | Memory | Extra | States | Activity interval | Solver limit |
|---|---:|---:|---:|---|---:|
| N8.txt | 8 | 0 | 8,882 | [0, 0.94] | 24 |
| E2.txt | 8 | 1 | 29,254 | [0.94, 0.9635] | 24 |
| N10.txt | 10 | 0 | 102,625 | [0.9635, 0.972] | 26 |
| candidate.txt | 12 | 1 | 4,749,044 | [0.972, 0.97770048] | 28 |

The graph starts with its state count. Each following row has an integer degree between zero and five followed by that many zero-based child indices. A certificate has 32 signed 32-bit integers in increasing slope order for each state, in row order, using the host byte order. The solver uses floating point to propose integers. The verifier can increase some intercepts during construction. Its final read-only pass checks every row using integer and rational arithmetic alone. Floating-point diagnostics, processor-specific rounding and the history of adjustments play no role in acceptance.

To check previously saved certificates independently, regenerate the graphs in the same row order. The `--strict` flag disables all certificate changes.

```bash
g++ -std=c++17 -O3 -fopenmp walks.cpp -o walks
g++ -std=c++17 -O3 -fopenmp -DZERO verify.cpp -lgmpxx -lgmp -o verify-zero
g++ -std=c++17 -O3 -fopenmp verify.cpp -lgmpxx -lgmp -o verify
./walks 8 0 > N8.txt
./walks 8 1 > E2.txt
./walks 10 0 > N10.txt
./walks 12 1 > candidate.txt
./verify-zero N8.txt 0 94000000 certificates/N8.cert --strict
./verify E2.txt 94000000 96350000 certificates/E2.cert --strict
./verify N10.txt 96350000 97200000 certificates/N10.cert --strict
./verify candidate.txt 97200000 97770048 certificates/candidate.cert --strict
```

## What one row proves

Let the activity lie in $[L,U]$ and write $S=10^8$. The two input endpoints are the integers $SL,SU$. The certificate stores $S D_{ik}$ for state $i$ and index $0\le k<32$. The verifier requires $|D_{ik}|\le4$. With slopes $b_k=0.17(k-9)$, or $b_k=0.12k$ for the first interval compiled with `-DZERO`, set

$$
H_i(t)=\min_k(D_{ik}+b_kt),\qquad \epsilon=10^{-6}.
$$

Each $H_i$ is concave and bounded above by $4$ using the slope zero. For the message $t=\log(1+R)$, the occupation-ratio recursion gives

$$
t=\log(1+\lambda e^{-s}),\qquad
s=\sum_{j\in A} t_j,\qquad
p(t)=1-e^{-t}=\left|\frac{\partial t}{\partial t_j}\right|.
$$

Here $A$ is any subset of the row's child positions that are present. For positive activity the target inequality is

$$
p(t)\sum_{j\in A}H_j(t_j)\le H_i(t)-\epsilon.
$$

For an empty subset it suffices to check $D_{ik}+b_k\log(1+\lambda)\ge\epsilon$ at the endpoint minimizing each line. This is the leaf check. The model at zero activity is deterministic.

Write $d$ for the full number of positions in the row. For a nonempty subset, split into two cases. The full case has $m=d$ and

$$
B_k=\sum_{j=1}^d D_{jk}.
$$

The proper-subset case has $m=d-1$. It is needed only when $d\ge2$. A bound valid for every proper subset is

$$
B_k=\sum_{j=1}^d \max(0,D_{jk})-\min_{1\le j\le d}\max(0,D_{jk}).
$$

This is the maximum sum over proper subsets including the empty subset. Both formulas allow choosing the same slope for every participating child. Thus $\sum_{j\in A}H_j(t_j)\le B_k+b_k s$ for each $k$.

Put $s_U(t)=\log(U/(e^t-1))$. For $b_k\ge0$ let $A_k=B_k$. For $b_k<0$ let $A_k$ be $B_k$ plus an upward rounding of $b_k\log(L/U)$. All negative slopes occur with $L>0$. Then $B_k+b_ks\le A_k+b_ks_U(t)$. The verifier checks

$$
\min_k W_k(t)\le H_i(t)-\epsilon,\qquad
W_k(t)=p(t)(A_k+b_ks_U(t)).
$$

For $L>0$ it covers the entire required range

$$
\log(1+L/(1+U)^m)\le t\le\log(1+U).
$$

For $L=0$ it checks this inequality above $t=0.03$. Below that point the leaf checks give $D_{jk}\ge\epsilon$ and all slopes are nonnegative. The slope-zero line and $p(t)\le t$ bound the child contribution by $t\sum_{j=1}^dD_{j0}$ even with omissions. The verifier compares this affine expression plus $\epsilon$ to every parent line at $0$ and $0.03$.

For completeness, $H_i(t)\ge\epsilon$ throughout the feasible interval. At the upper endpoint this follows from the leaf check. At the lower endpoint for $L>0$, use $\lambda=L$ and all $d$ child messages equal to $\log(1+U)$. The full-row inequality applies to these arguments and the child leaf checks give nonnegative contributions. Concavity supplies the intermediate bound. For $L=0$ the leaf check at zero suffices. It follows that the derivative contraction factor can be taken to be $1-\epsilon/4$.

## Certification between grid points

The mesh size is $h=1/1000$. The verifier rounds the required range outwards. At each mesh point it computes $H_i$ exactly by the lower convex hull of the pairs $(b_k,D_{ik})$. Since the slopes are equally spaced, the determinant test in `Hull` needs only differences of integer indices and intercepts. The successive secant slopes on the hull increase, so an increasing $t$ moves the minimizing index only downwards. For $W$ the verifier may use any line meeting the bound. Its hull is only a way to choose candidate lines.

On the covered grid $p\ge0.029$ and $-1\le s_U\le4$. The checked coefficient bounds give $|A_k|\le21$ and $|b_k|\le4$. Direct differentiation yields

$$
W_k''(t)=-(1-p(t))\big(A_k+b_k(s_U(t)+1/p(t))\big)\ge-180.
$$

Consequently, each $W_k$ lies below its endpoint chord plus $180h^2/8$. Concavity places $H_i$ above its own chord. The endpoint test reserves $\epsilon$, the chord error, and $52/S$ for rounding the two grid quantities used to evaluate $W$.

On one mesh cell choose line $a$ at the left endpoint and line $b$ at the right. Their own endpoint slacks, after reserving these errors, are $m_0,m_1\ge0$. If either line also works at the opposite endpoint, its chord covers the cell. Otherwise write $d_0$ for the deficit of line $b$ at the left and $d_1$ for the deficit of line $a$ at the right. The first chord is valid up to fractional position $m_0/(m_0+d_1)$. The second is valid from $d_0/(d_0+m_1)$. Their intervals overlap exactly when $m_0m_1\ge d_0d_1$, the integer comparison in `testW`.

## Directed numerical bounds

The setup phase uses exact GMP rational arithmetic.

- For $e^t$, the verifier sums through degree 19. Twice the next term bounds the remaining tail since $0\le t\le0.683$.
- For $\log r$ with $1/2\le r\le64$, divide by two until $r\le2$ and add back the corresponding multiple of $\log2$. With $y=(r-1)/(r+1)$, the odd series for $2\operatorname{atanh} y$ through degree 35 has tail bounded by $2|y|^{37}/(37(1-y^2))$. The combined error for at most seven terms of this form is below $10^{-13}$ since $|y|\le1/3$.
- At every grid point the integer table entries $P,F$ satisfy $|P-Sp|\le2$ and $|F-Sp s_U|\le2$. The code checks all endpoints of enclosing rational intervals, including both signs of $s_U$. Therefore $P(S A_k)+F(S b_k)$ differs from $S^2W_k$ by at most $2(21+4)S<52S$.
- Parent lines have scale $S$ exactly at the mesh points since $S b_k$ is divisible by 1000. The padded chord tests use scale $S^2$. With the enforced ranges every endpoint value and difference has magnitude below $4\cdot10^{17}$, within signed 64-bit range. Products in the chord overlap test are below $1.6\cdot10^{35}$, within signed 128-bit range.

The final pass rechecks the coefficient range and all inequalities from scratch, including rows whose coefficients were never adjusted. It exits unsuccessfully if any check fails.

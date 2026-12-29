# Direct verification of the last activity band

**Result.** The published direct certificate passes for every uniform activity in
$[0.97770048,0.9784]$. An independent integer check of all 4,749,044 rows
proves at least $0.00002370$ of slack against the selected endpoint chords,
before the interpolation allowance. The required allowance and margin total
$0.00002350$. A separate geometric check verifies every explicit rejection,
every suffix transition and every class multiset.

The audited source is [DiscreteAlias/cubic-hard-core, commit 53be0a5](https://github.com/DiscreteAlias/cubic-hard-core/tree/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing).
The [scalar extension](https://github.com/DiscreteAlias/cubic-hard-core/tree/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing/extension)
uses this band as its premise for an endpoint of 0.9784215.
The published scalar scripts ran during replay. The independent checks here
address the graph and direct band. They leave the separate scalar implication,
earlier bands and the passage to strong spatial mixing to their respective proofs.

## What the replay established

The generator with memory 12 and extra words enabled produced the expected
graph. We supplied the digest-checked graph through `GRAPH`, retained the
integer table through `CERT_DIR` and ran the published mode `84`. The only
source edit made by that replay to the original checker widens the upper input
guard from 97,770,048 to 97,840,000. Both endpoints have denominator $10^8$.

Of 4,749,044 initial rows, 1,562,912 failed. Seventeen rounds changed the
weights. The next round found no further failure on its three active rows.
Two complete passes then found zero failures, one after repair and one after
reloading the saved bytes with `--strict`. All 28 search diagnostics and all
repair counts agree with the pinned logs after omitting CPU timings.

| File | Bytes | SHA-256 |
|---|---:|---|
| `candidate.txt` | 147,242,691 | `164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246` |
| `tables/97840000.cert` | 607,877,632 | `a5aae5fcb1e7115f8c52908f5fb5d61770f8666d4183988f0275a8f1e16873c2` |

The table digest identifies this run on little-endian x86-64. The floating-point
proposal may differ by processor or compiler. Every replacement table must
satisfy the integer checks. The graph digest is fixed.

## Geometric verification

[extract.py](extract.py) instruments the pinned generator to emit its **raw**
trie before fallback completion and its proposed class assignment after
refinement. [geometry.cpp](geometry.cpp) treats both as data to verify.
It first checks the trie is a rooted tree of prefixes. Each nonroot node has
one parent and every node is visited. Its direct rejections are checked as follows.

- For a word of even length 4 through 14, the initial symbol records the previous
  move. Starting at the terminal origin, compose the inverse changes of
  coordinates, including the step translations, in reverse order. In the
  first frame the terminal point must be the old vertex, its absent back
  neighbor or a neighbor preceding the first move in that row's order.
- A 15-symbol word starts with symbol 1, the last choice in every order.
  In the frame immediately after that step the old vertex is $(-1,0,0)$.
  The forbidden point must be within distance one of it and distinct from the
  current origin. All six such sites are absent.
- For all 25 previous/next symbol pairs in all 48 signed coordinate frames,
  compare the affine map on the origin and the three basis vectors with the
  forward move and prescribed turn. This verifies the maps on every lattice
  point, including frames of determinant $-1$. The checker compares the
  six-site deletion sets explicitly for all 240 last-choice cases.

The checker finds proper suffixes by dropping initial letters and rescanning
the raw trie from its root. For each of five possible symbols it follows
shorter suffixes until a move or a checked rejection is present. The resulting
state label remains a suffix of the consumed word. Starting with virtual
symbol 0, an inherited rejection therefore has a forbidden suffix witness.
The extra words start with 1 and cannot consume the initial virtual symbol.

At every raw prefix the sorted list of successor classes, including
multiplicities, agrees with its graph row. This proves that the quotient
preserves the allowed child multisets. Completeness of the forbidden-word
list is unnecessary because omitting an obstruction only enlarges the family.

| Checked quantity | Count |
|---|---:|
| Raw prefixes | 20,376,419 |
| Explicit rejections | 11,130,914 |
| Inherited rejections | 17,282,482 |
| Allowed transitions | 73,468,699 |
| Classes | 4,749,044 |
| Initial class, zero-based | 1 |

The three transition counts sum to exactly five times the raw prefix count.

## Independent arithmetic

Write $L=0.97770048$, $U=0.9784$, $S=10^8$, $T=10^9$ and
$b_k=0.17(k-9)$ for $0\le k<32$. Each stored integer represents $S D_{ik}$.
For parent $i$ use $H_i(t)=\min_k(D_{ik}+b_k t)$, $p(t)=1-e^{-t}$ and
$s_U(t)=\log(U/(e^t-1))$.

[grid.py](grid.py) computes every transcendental enclosure using only
integers. To enclose $e^x$ for $0\le x\le4$ it rounds each positive Taylor
term outward at scale $10^{30}$ through order 38. Twice the upper bound
on term 39 covers the remaining tail since later ratios are at most $4/40$.
Reciprocals handle negative inputs. For logarithms it bisects at scale
$10^{13}$ and verifies both brackets by exponentiation. It bounds $Tp$ and
$Tp s_U$ separately, allowing both signs of the latter. Outward rounding
of $\log(1+L/(1+U)^m)$ gives starting mesh indices $401,222,118,61,31$
for $m=1,\ldots,5$. The last mesh index is 683.

[rows.cpp](rows.cpp) evaluates all 32 parent lines exactly at every required
mesh point, without a convex hull. For each slope it sums all child
intercepts for the full case. For a proper subset it sorts the occurrences
and adds only the positive entries among the largest $d-1$ for row degree
$d\ge2$. It adds the upward-rounded correction $\min(b_k,0)\log(L/U)$ to
each sum, giving $A_k$. Thus for any retained subset in the appropriate
case, with child messages summing to $\log(\lambda/(e^t-1))$,

$$
p(t)\sum_j H_j(t_j)\le W_k(t)=p(t)(A_k+b_k s_U(t)).
$$

The checker rounds each term of $STW_k$ upward using the appropriate
signed interval endpoint. It tries to continue the current line across a cell.
If that fails, it independently scans all 32 lines at both endpoints. A
single line passing both endpoints covers the cell by its chord. Otherwise
let $m_0,m_1$ be the endpoint slacks of the two selected lines after reserving
$0.00002370$, and $d_0,d_1$ their deficits at opposite endpoints. When
both deficits are positive, their valid chord intervals cover the cell exactly
when $m_0m_1\ge d_0d_1$. Each line used on a portion of a cell passes at
one of its own endpoints, as required for the scalar extension.

The enforced bounds $|D|\le4$, $|A|\le21$, $|b|\le3.74$,
$0.029\le p<1/2$ and $-1\le s_U\le4$ imply

$$
W_k''=-(1-p)\left(A_k+b_k(s_U+1/p)\right)\ge-180.
$$

Hence the excess over a chord is at most $180(0.001)^2/8=0.00002250$.
Concavity places $H_i$ above its chord. Subtraction leaves at least
$0.00000120$ of direct slack. The leaf test separately bounds every line
at the activity endpoint minimizing that line. On this table its smallest
lower bound is $0.00004583$.

At scale $ST$, every endpoint difference has magnitude below
$27ST=2.7\cdot10^{18}$ by the displayed bounds. Signed 64-bit arithmetic
suffices. Products of two such differences are below $7.3\cdot10^{36}$ and
fit in signed 128 bits. All 32-bit parent line values before scaling by $T$
have magnitude below $7S$.

| Independent check | Result |
|---|---:|
| Mesh endpoints, counted per row and case | 5,314,319,392 |
| Mesh cells | 5,304,906,163 |
| Cells requiring a fresh line search | 136,731,976 |
| Nontrivial two-line overlap tests | 16,643,415 |
| Largest absolute corrected intercept | 7.61159891 |
| Failed rows | 0 |

## Attempts to falsify the checks

[controls.py](controls.py) runs twelve small tests against the published
strict checker. Two valid fixtures pass. The ten rejected cases include a
repeated child, malformed data, an excessive endpoint, a failed leaf, a row
passing the full test but failing the omission test, and an uncovered
crossing inside $[0.466,0.467]$. For this crossing both endpoint tests pass.
Raising only the parent's constant line from 0.3727 to 0.3729 restores
acceptance. [geometry_controls.py](geometry_controls.py) separately forges
a prohibition of three straight steps and replaces one class edge by a
duplicate. Both modifications are rejected for the expected reasons.

## Reproduction

Use Bash, GNU core utilities, GNU C++17 with OpenMP and GMP development
headers, and Python 3.11 or newer. The recorded run used GCC 14.2.0 and
Python 3.12.16. Allow 4 GiB of RAM and 2 GiB of free space for sequential
runs. The direct replay needs a writable checkout because its upstream
script makes a temporary build directory in `mixing/extension`.

From this directory, with the repository root at
`../../..` and a fresh output directory named `run`, execute

```bash
OMP_NUM_THREADS=5 bash reproduce.sh full ../../.. run
bash geometry.sh ../../..
```

Mode `check` replaces `full` to reuse `run/candidate.txt` and
`run/tables/97840000.cert`. Mode `controls` runs only the small strict-mode
fixtures. The geometry driver independently rebuilds its witnesses in a
temporary directory and checks the graph digest before the geometric tests.

[Walk counts](walks.log) · [Search and repair record without CPU timings](replay.log) ·
[Output hashes](output.sha256) · [Independent row results](rows.log) ·
[Strict controls](controls.log) · [Geometry and controls](geometry.log)

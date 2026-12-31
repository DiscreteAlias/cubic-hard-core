# A required turn now needs at least six visible sites

At unit activity consider the [physical stationary problem](../../../physical/stationary.md) on induced cubic regions with the prescribed orders. At a source with four children and nonzero incoming symbol write $D$ for the number of two-edge paths and $M$ for the set of distinct visible sites at distance two. Define
$$
S=\{\text{such sources with }D\le8\text{ or }|M|\le5\}.
$$

Let $E_{9,6}$ denote a sampled pair $v\to i\to x$ satisfying **all** the following conditions.

* The source has four children and a nonzero incoming symbol, $D\ge9$ and $|M|\ge6$.
* The first step has symbol $j\ne0$. Arm $i$ has at most three exits. At three exits, symbol 0 must be absent if $j=1$, and symbol 3 must be absent if $j=3$.
* The site $x$ also touches a different present arm of $v$.

**Theorem.** Let $\sigma$ be the mean score $\mathbb E[\log p+H(a)]$, with natural logarithms. For any stationary physical law,
$$
\sigma-\Pr(E_{9,6})\log40+\Pr(S)\log(1251/1250)
\le\log(99929867/10^8).
$$
Consequently **$\Pr(E_{9,6})>1/5258$ at zero score**. The [rise of at least 184,600](../paths/README.md#the-cost-of-a-large-shell) applies to each counted pair on a lift carrying the joint occupations. Their contribution alone to expected positive variation exceeds $184600/5258>35$ per step.

This removes all five-site sources from the required count, including all 366 one-exit cases and all 34 possible cutoffs. It does not exclude those sources as states. It leaves the existence of a zero-score law and strong spatial mixing at one open.

## Proof

Each visible site lies on one or two two-step paths. At most four distinct sites give at most eight paths. With exactly five sites there are only two new totals, nine and ten. The [contact enumeration](proof.md#encoding-the-joint-restrictions) covers 682 cases with nine paths and 16 with ten. The cases are labeled by incoming symbol, missing arm and visible set. Different compatible histories of the same labeled set need only one entry.

A [second check of the contact catalog](forward.py) builds four-step histories in the forward direction without importing the maximal masks. It takes subsets of the entire ambient sphere, reconstructs the ordered destination symbols and matches every catalog entry one to one. It enumerates all $2^9$ arm and shell spins with vacant source to check each ordered contact type. With separate rational exponential bounds it verifies all 2,792 arm limits and 698 source limits.

Use one simultaneous table of intercepts. The [independent endpoint sweep](../paths/review/sweep.md) supplies the ordinary marked inequality with the [sharpened rate](../paths/review/README.md) $Q'=99929867/10^8$ and the degree-sum-eight two-step inequality. The [five-site check](proof.md) with **all weights equal to 1** on classes 0 through 3 gives on every remaining source in $S$
$$
p_v\sum_i p_i\sum_{x\in N_i}U_{ix,0}(t_{ix})
\le(997/1000)U_{v,f}(t_v)
$$
for every entering flag. Here $N_i$ is the set of actual exits of $i$. The paired upper bounds use the joint exterior restrictions on the ordered arm odds and the source. The two paths to a shared site may have different terminal coordinates and heights.

Use [two steps at a time](../paths/README.md#counting-overlapping-visits) on $S$, resetting the flag after each block. Ordinary marked steps suffice elsewhere. As before we may skip a bounded initial segment to use the past masks. Every charged pair consists of two ordinary steps, so its first step begins outside $S$ and the pair lies in $E_{9,6}$. Charging all remaining occurrences can only decrease the path sum. Each block covers at most two visits to $S$, paid for by $(997/1000)(1251/1250)^2<(Q')^2$. The uniform height bounds and a final unmatched step give only a constant factor. Conditional log-sum and the entropy chain rule yield the displayed inequality upon division by length and passage to the stationary limit. Also $40(Q')^{5258}<1$, so the unpenalized path sum over length $n$ paths with at most $n/5258$ such pairs decays exponentially.

## What remains at nine paths

Each shared site adds one to $D-|M|$, and the sampled exit must be shared. Thus at exactly nine paths a counted event must have six, seven or eight visible sites. The [enumeration](frontier.py) gives the following numbers using the same history masks. An eligible source has at least one possible pair. A pair counts the labeled source together with its selected ordered route. These are counts of local possibilities, with no claim of positive stationary mass.

| Sites | Paths | Labeled sources | Eligible sources | One-exit routes | All qualifying routes |
|---:|---:|---:|---:|---:|---:|
| 6 | 9 | 11,110 | 11,043 | 5,983 | 38,742 |
| 7 | 9 | 15,526 | 15,321 | 4,652 | 34,922 |
| 8 | 9 | 2,441 | 2,101 | 201 | 2,735 |
| 9 | 9 | 27 | 0 | 0 | 0 |

There are **28,465 eligible source masks and 76,399 routes** in this slice. Some sources offer two different one-exit choices. The [subsequent joint-mask calculation](../ten/README.md) covers all these sources and forces at least ten paths with frequency above $1/60127$. A separate degree-only search allowing nine paths in the old two-edge test did not converge in 36 passes. Failure of a search for sufficient inequalities cannot establish a physical obstruction.

## Replay

Use the [same toolchain](README.md#reproduction) and allow 3 GiB of memory and 2 GiB of temporary disk. The full command from the repository root regenerates the original proposal, repairs it at degree sum eight, adds the 698 cases and runs both read-only tests.

~~~sh
MODE=all bash consistency/reversals/turns/shell/replay.sh
python3 -IB consistency/reversals/turns/shell/frontier.py
~~~

As in the [34-case replay](exceptions.md#reproduction), supply `walk.txt eight.bin` to skip the first two stages. To verify an existing refit directly use

~~~sh
MODE=all PREPARED=1 bash consistency/reversals/turns/shell/replay.sh walk.txt five.bin
~~~

The [recorded verification](full.log) is the last mode. The [small census](frontier.log) can be checked separately.

The search starting at the eight-path heights took 22 passes. The final native little-endian table has 510,099,500 bytes and SHA-256 `acbca93f75a9c515791508f67ad6404425672b86b21362f632e630b8d6c331d8`. The read-only tests cover 9,192,927 compatible combinations in classes 0 through 3. The closest signed integer gap after reserves and rounding was $-200$ in class 3, with nonpositive required. The sign uses the units in the [numerical proof](proof.md#bounding-the-terminal-sum). The 724,758 class 4 checks also pass on this same table. Consequently the [additional signed cost](exceptions.md#what-the-signed-data-add) remains valid with $G$ defined using the larger $S$ of this theorem and $B$ still the 34 exceptional sources.

## Second numerical implementation

The [additional verifier](repeat.cpp) uses the rational line intersection utilities of the [independent sweep](../paths/review/sweep.md). It scans every allowed arm node for every one of the 50 support slopes. It finds upper lines at midpoints by comparing rational intersections. At the parent it takes a lower envelope of the sign-adjusted lines and compares directly against $997/1000$ for classes 0 through 3 and $974/1000$ for class 4. This avoids the recursive maximizer search and the rescaling by the ordinary rate. It uses the same interpolation reserves, walk, mesh, checked contacts and proposed heights. These are two implementations of the same sufficient inequalities.

The [minimum margins](repeat.log) after reserves, in units of $1/(160000\cdot10^8)$, are positive in all five tests. The smallest is 830 in class 3. This check supplements the full replay, which also tests the ordinary and degree-sum-eight inequalities. With the exported full refit run

~~~sh
bash consistency/reversals/turns/shell/repeat.sh walk.txt five.bin
~~~

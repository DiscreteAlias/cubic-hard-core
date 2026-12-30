# Exempting the 34 geometries for arbitrary actions

The [full five-site theorem](full.md) extends the exemption to all 698 labeled five-site sources with nine or more paths. This page records the separate 34-case certificate.

At unit activity take the [physical stationary problem](../../../physical/stationary.md) for the prescribed orders. Use the [nine-path event](../paths/README.md) $E_9$ and the class $L$ of four-child sources with nonzero incoming symbol and at most eight two-step paths. Let $B$ be the 34 exceptional geometries of the [one-exit classification](../signed/five.md), **irrespective of the chosen arm or its response**. Define
$$
S=L\cup B,\qquad E_{\rm out}=E_9\cap\{v\notin S\},\qquad
Q'=99929867/10^8,\quad c=1251/1250.
$$

**Theorem.** For any stationary physical law of mean score $\sigma$,
$$
\sigma-\Pr(E_{\rm out})\log40+\Pr(S)\log c\le\log Q'.
$$
In particular **$\Pr(E_{\rm out})>1/5258$ at zero score**. The entire required frequency can be counted outside all 34 geometries. This leaves open whether they occur in an equality law.

The statement is about a smaller set of sampled pairs. Every pair still has at least nine two-step paths available at its source. If the pair goes through a one-exit arm with exactly five distinct visible sites, it must be one of the 332 nonexceptional geometries. In the signed critical lift each such pair has $a_k\ge a_i/128$. The theorem does not require a positive fraction of the pairs to have that particular form.

## Refit and proof

On the earlier eight-path heights the weighted test passed but the unweighted two-step test on class 0 left 215 walk rows. We allowed the intercepts to increase. For each offending row and parent slope raise each deficient intercept to the required integer ceiling. Changes to successors may require new one-step tests, and changes at distance two may require new block tests. The [refit program](refit.cpp) uses this dependence only to propose heights. It is unnecessary to trust the schedule or to assume monotone behavior of the rounding rules.

On the resulting table the [read-only checks](exceptions.log) establish simultaneously

* the ordinary marked test with rate $Q'$,
* the two-step test at rate $997/1000$ on $L$,
* the [five-site test](proof.md) at rate $997/1000$ on $B$ with all path weights 1, and
* the same five-site test at rate $974/1000$ on $B$ with the [entropy weights](entropy.md).

For the third test take all arm multipliers equal to one, without a divided terminal. The arm curvature reserve is always 750 units. The fourth test uses the same formulas as the [earlier signed result](README.md), now evaluated on the refit.

The first three tests suffice for the theorem. Use the unweighted two-edge rule at every visit to $S$ reached at a block boundary. The rule is independent of the action probabilities. An ordinary marked charge can now arise only from $E_{\rm out}$. Each two-edge block pays the factor $c$ for up to two visits, since $(997/1000)c^2<(Q')^2$. Ignore a bounded initial segment for the past masks. The [path-sum argument](../paths/README.md#counting-overlapping-visits) gives the asserted inequality. It also gives exponential decay of the unpenalized sum for paths with at most $n/5258$ such events, since $40(Q')^{5258}<1$.

## What the signed data add

Let $G=\{v\in B,\ v_{\rm previous}\notin S\}$. In the [signed critical construction](../../../joint/flow.md) the left side can be increased by
$$
\mathbb E\left[\mathbf1_G
\max\left(0,\log(997/974)+\sum_{jy}F_{jy}\log w_{jy}\right)\right].
$$
Indeed the unweighted and weighted block estimates are available at the **same** source on the **same** heights. At each selected start in $B$, apply the stronger conditional log-sum bound before sampling either step. Every visit in $G$ starts a block up to bounded endpoint losses. In particular at $a_k\le a_i/100$ the bonus on $G$ is at least $\log(997/974)+a_i\log40$. This gives a quantitative cost in addition to the unconditional exemption.

## Reproduction

From the repository root use the [signed replay toolchain](README.md#reproduction). The following generates both the eight-path heights and the refit, then checks the latter from scratch.

~~~sh
MODE=exceptions bash consistency/reversals/turns/shell/replay.sh
~~~

To start with the previous exported heights, supply `walk.txt eight.bin`. Set `EXPORT_REFIT` to a new path to retain the generated proposal. A full read-only test of an existing proposal uses

~~~sh
MODE=exceptions PREPARED=1 bash consistency/reversals/turns/shell/replay.sh walk.txt exceptions.bin
~~~

The recorded verification uses this last mode. It covers all 359,225 walk rows and 166,913 eligible rows for the earlier tests, then 724,758 walk and geometry combinations in each of the two additional tests. The candidate search used the 215 known violations to initialize its first pass. The published generator scans all candidates on that pass. Both searches round $P(0)$ up by one extra unit, while the final independent sweep uses $1/2$ exactly.

The published generator also reproduced the candidate byte for byte in 14 passes. The native little-endian table used here has 510,099,500 bytes and SHA-256 `0b106cfdb65ab595715c2a2b73c892e6f7b00c4d0a2b3805596eb1dea94db09f`. The endpoint checks and the reserves certify the inequalities independently of the digest.

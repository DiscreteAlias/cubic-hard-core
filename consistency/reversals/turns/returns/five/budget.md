# An unrestricted bound through 500 steps and at all lengths

Use the [pair rule](windows.md#a-second-stopping-rule-with-a-larger-frequency) at activity one. Charge the step out of a full vertex with a full predecessor and occupation in $[0.115,0.335]$. On arrival keep the flag that the previous vertex was full. All estimates below allow any initial flag. Let $h$ be the original pair height, $R_l$ the operator for the first charge at step $l$, and $R=\sum_{l\ge1}R_l$.

**Theorem.** The following bounds hold for every finite physical occurrence and on limiting trees. Each line permits every possible gap, in particular any number of isolated full vertices, turns and direct nonfull steps before the charge. The two lines use different weights.

| Range of the weight | Bound on $R_{\le500}g/g$ and on $Rg/g$ |
|---|---:|
| $h\le g\le1.462227 h$ | $25/24$ |
| $h\le g\le1.2 h$ | $<1.08338$ |

Both factors exceed one. For comparison, in $h$ alone the [49-site construction](failure/README.md) forces at least 1.084635497 at a single step. The spread 1.2 is enough to put a uniform all-length upper bound below that particular fixed-height lower bound. This leaves open the smaller target needed for mixing.

## Proof

Use [the same finite pressure test](pressure.md#verification-of-2) with $q=1$ and $\alpha=0.96$ at a pair in the stated band. The multiplier at a charge is
$$
 0.96+W_s,\qquad W_s=(p_s-0.225)^2+0.004(p_s^*-p_s).
$$
Here $p_s^*$ is the source occupation with its whole present second shell unblocked. In particular $0\le W_s\le 0.11^2+0.004/2$, so one is a valid upper multiplier on a cell crossing an endpoint. All other steps have multiplier one. The [integer verification](budget.log) accepts on pass 41. With the resulting height $F$, the sum over all outgoing children of the edge weights $m_s p_s F_i/F_s$ is at most one. Stop on the first charged edge. These paths are prefix-free and contribute only one multiplier different from one. Thus
$$
 0.96 RF+R^{W}F\le F,
$$
where $R^{W}$ additionally multiplies each path by $W_s$ at the last source. This follows by truncating at any depth and then taking the increasing limit. It keeps the signed common-exterior term even when intervening runs have arbitrary length.

For all rows, flags and $t=-\log(1-p)\ge1/33$, the [envelope comparison](compare.cpp) gives
$$
 F/h\le1.065082,\qquad h/F\le1.372877 .
$$
Both are minima of positive lines in $u=2^{24}t$. On any piece of the numerator the quotient is a maximum of ratios of two affine functions, each monotone or constant. Check the left endpoint $2^{24}/33$ and each subsequent change of the minimizing numerator slope. At a tie take the smallest slope. The next change is the least crossing with any smaller slope. Once the numerator has slope zero the quotient cannot increase. The check uses signed 64-bit integers, with intercepts at most $12\cdot 2^{24}$ and common denominators at most 33. Before multiplying by a million each scaled line value is below $10^{10}$.

Consequently $g=1.372877 F$ has the first stated spread and factor. For the second row take $g'=(g+1.312 h)/2.312$. Use $Rh\le(0.9925/0.89)h$ from the first pressure inequality. Since $g\ge h$ and $25/24<0.9925/0.89$,
$$
 \frac{Rg'}{g'}\le
 \frac{25/24+1.312(0.9925/0.89)}{2.312}
 =\frac{668773}{617304}<1.08338.
$$
The spread follows from $1.462227+1.312<1.2\cdot2.312$.

## Replay

After [exporting the pressure tables](failure/README.md#replay), run `bash budget.sh walk.txt prices/p1.bin`. Allow another 66 MiB for the temporary table. The script repeats the tangent calculation, checks both continuous ratios and tests the new table with the [separate verifier](audit/README.md) using occupation chords and a different shell count. The latter checks 79,191,238 cells including refinements. Its single-table mode selects this sixth test. Its five-table mode still selects the original five tests.

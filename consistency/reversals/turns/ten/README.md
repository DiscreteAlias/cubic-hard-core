# A compulsory shared turn with ten or more paths

A [sharper frequency and return estimate](../transfer/README.md) uses this certificate and also rewards sampled pairs with exactly nine paths. It gives a frequency above $1/60122$.

At activity one use the [prescribed orders](../../../../mixing/README.md#which-branches-are-impossible) and the [stationary physical problem](../../../physical/stationary.md). A source has four children and nonzero incoming symbol. Let $D$ count all two-edge paths from the source, and let $M$ be their set of destinations in lattice coordinates.

Let $E_{10,6}$ be the following event on a sampled pair of steps.

* At the source $D\ge10$ and $|M|\ge6$.
* The next arm has symbol $j\ne0$ and at most three exits. At three exits, symbol 0 must be absent for $j=1$ and symbol 3 must be absent for $j=3$.
* The chosen exit is adjacent to another present arm at the source.

**Theorem.** Every zero-score stationary law would satisfy
$$
\Pr(E_{10,6})>1/60127 .
$$
The [earlier theorem](../shell/full.md) still requires $\Pr(E_{9,6})>1/5258$. The new event is strictly more restrictive and the guaranteed frequency is lower. Each new event inherits the [rise of at least 184,600](../paths/README.md#the-cost-of-a-large-shell) on the ordinary lift. Both statements are necessary conditions. The existence of such a law is open.

A source is exempt, in a set $S$, if at least one of the following holds.

1. $D\le8$.
2. $|M|\le5$.
3. $D=9$ and a route satisfying the last two bullets is available.

With $\sigma=\mathbb E(\log p+H(a))$ in nats, $q=0.99993865$ and $c=1.0000136$, the stronger inequality is
$$
\sigma-\Pr(E_{10,6})\log40+\Pr(S)\log c\le\log q. \tag{1}
$$
Exemption is a choice of where to take a two-edge block. A nine-path source without a qualifying route can never generate an ordinary penalty, so it requires no new inequality.

## Keeping the common second shell

The [earlier count](../shell/full.md#what-remains-at-nine-paths) found 28,465 eligible nine-path sources with six or more visible sites. A degree-only search allowing nine paths did not converge in 36 passes. Here each arm must use exactly the visible sites touching it. This simultaneously constrains which exits occur together and the largest possible source occupation.

The [catalog](catalog.py) checks the [21 maximal masks](../geometry/README.md#checking-the-history-and-the-extensions). For each incoming turn and hole it enumerates all subsets, counting a visible set once. At each arm $i$ transform the common mask to the arm's frame by the prescribed signed rotation. Earlier siblings of the arm have the opposite parity to the shell sites. They cannot remove any of its exits $N_i$. Two paths to a shared site may still have different conditional occupations and terminal heights.

| Visible sites | Eligible labeled sources | Qualifying routes |
|---:|---:|---:|
| 6 | 11,043 | 38,742 |
| 7 | 15,321 | 34,922 |
| 8 | 2,101 | 2,735 |

For $D=9$ a shared route rules out nine distinct sites. Use the arms in the prescribed order. For $0\le j\le4$ put
$$
Z_j^*=\sum_{A\subseteq\{j,\ldots,3\}} 2^{|M\setminus\bigcup_{i\in A} N_i|},
$$
using lattice coordinates here. This is the partition sum with vacant source, the first $j$ arms vacant and no exterior blocks. With occupied source the sum is $Z_4^*$. Conditioning on the exterior can only block some vertices of $M$. They have the same parity as the source, so [signed association](../../../joint/flow.md#compactness-of-local-responses) bounds the actual source occupation above by the unblocked value. The bound survives averaging.

Write $t=-\log(1-p)$, $P(s)=1/(1+e^s)$, $T(s)=\log(1+e^{-s})$. Thus at the source $v$,
$$
s=\sum_i t_i=\log((1-p_v)/p_v)\ \ge\ \log(Z_0^*/Z_4^*).
$$
Compute the integer part of 200 times this last logarithm and round it down to the nearest member of $\{161,175,189,205,222\}$. For each comparison the positive exponential series through term 40 has tail at most one tenth of term 40 on $[0,695/200]$. The catalog also records valid upper indices for individual arms. This nine-path test uses only the source index and the full exit masks.

## One weight for all the tests

Use the [71 signed slopes and five flags](../audit/README.md#flags-slopes-and-integer-comparisons) on 359,225 walk rows. The [refit](refit.cpp) starts from the published five-site intercepts. On the final table $U$ it verifies all of the following, with $B=10^8$, $Q=0.999940$ and $\rho=0.999850$.

* For ordinary steps, use every actual subset and every incoming flag. Check the original one-edge inequality with the factor $1/40$ on marked completions at node rate $Q$ and reserve $307/B$.
* On sources with $D\le8$, use the [two-edge degree budget](../paths/README.md#combining-the-arms) with rate $\rho$.
* At five sites with nine or ten paths, check [all 698 contacts](../shell/proof.md#encoding-the-joint-restrictions) with unit weights at rate $\rho$. An additional weighted check on class 0 also runs at $\rho$. We make no claim here about the sharper signed rate on this new table.
* At every new nine-path source use rate $\rho$ with the joint mask and source bound above.

In each two-edge test, for **every** entering flag $f$, the required inequality is
$$
p_v\sum_i p_i\sum_{x\in N_i}U_{ix,0}(t_{ix})\le \rho U_{v,f}(t_v). \tag{2}
$$
Heights at successors two steps away use flag zero. The ordinary horizontal bound is $U\le0.64574371$ and all heights are at least $3\cdot10^{-6}$ by the ordinary endpoint reserve and concavity.

### New nine-path comparisons

At each row consider all catalog entries with the same incoming symbol for which the four arms and all specified exits are legal in the walk. Including extra cases from incompatible pasts is safe. The final pass tests **241,181,776** row and mask combinations.

For each arm and each $\alpha=(k-37)/16$ with $0\le k<50$, form an upper bound on
$$
p_i\sum_{x\in N_i}U_{ix,0}(t_{ix})+\alpha t_i.
$$
At a leaf use $\alpha\log 2$ with outward rounding. Otherwise, for $d=|N_i|$, use the [arm support calculation](../shell/proof.md#bounding-the-terminal-sum) with multiplier 1, no divided terminal and grid indices $6d$ through $\min(139d,694)$ in units of $1/200$. These cover $\sum_x t_{ix}$ since $0.030768\le t_{ix}\le0.693148$. A five-exit arm can extend beyond the earlier five-site upper index 555. The same curvature bound applies up to 694 since $P''\ge0$, $P\le1/2$ and $|P'|\le1/4$ on that interval.

Sum the four supports at the same slope. For each row and each of the five source index groups, maximize that sum over compatible masks at each slope. Subtract $\alpha s$ to obtain an upper line. Apply the same parent test from the group index through 555, since $s\le4\log2$. This allows arbitrary combinations of arm occupations subject to the common sum. The arm and parent interpolation reserves in grid units are 750 and 700. The parent test rounds the target up after multiplication by $Q/\rho$ and compares it to $Q$ times every parent line with the least intercept over all flags. Passing therefore proves (2). The [integer size bounds](../shell/proof.md) apply unchanged. The two-step rates are at most one, and none of the longer arm intervals increases a product bound.

The first pass found 22,223 rows failing the new comparison. Each intermediate pass retains only a mask attaining the maximum at each group and slope from the first pass. This accelerates the search. A zero failure count triggers a new **full** pass, recomputing discounts, arms, every ordinary comparison, all earlier blocks and the entire catalog on the frozen candidate table. The largest signed integer gaps were 0 for ordinary comparisons and $-40$ for the new blocks after reserves. All tests passed. Only the final simultaneous pass is proof.

## From local bounds to frequency

The [interior maximum estimate](../paths/review/README.md#interpolation-at-an-interior-maximum) applies with horizontal cap $H=0.645744$ and the present $Q$. With the same cut $47/200$, both interpolation losses are below 219.63 grid units and $219.63+135H<307$. Thus the ordinary rate on the continuum is $Q-135/B=q$. The [rational checks](rates.py) give $\rho c^2<q^2$ and $40q^{60127}<1$.

Take blocks of length two on $S$ and ordinary steps elsewhere. Reset the flag after a block. Every ordinary charge comes from two ordinary steps. The initial one must have started outside $S$, and its chargeable exit rules out a nine-path source with no qualifying route. Hence each charge is in $E_{10,6}$. Dividing out every additional occurrence by 40 only decreases the sum. Each two-edge block can cover two visits to $S$, paid for by $\rho c^2<q^2$. The uniform upper and lower bounds absorb the initial history and any unfinished edge. Applying the [path entropy argument](../paths/README.md#counting-overlapping-visits) proves (1).

For the first returns of $E_{10,6}$ itself, the [block boundary proof](../returns/README.md#what-the-factor-40-buys) gives
$$
\sum_{k\ge2}q^{-k} R^{10}_k U\le40U
$$
at flag zero. In fact a completion ends with a step from an arm of degree at most three. It cannot start a two-edge block or end one, since the source of that pair lies outside $S$. Its flag resets to zero. This gives the same exact mixing criterion with the new event. The [29-step proof](../returns/coupled/audit/README.md#walk-and-stops) also applies to the new first returns, since its recursion permits continuing at every possible stop. Simply comparing the two sets of first returns by inclusion would be invalid.

## Gaps between ten-path completions

For the new event let $L^{10}$ retain endpoints with a two-edge continuation. Write $h$ for the unnormalized 32-mesh proposal and $U$ for the new table with flag zero. Set $h_{10}=\min(h,54U)$. Then
$$
 L^{10}_{\le29}h_{10}\le0.9963 h_{10},\qquad
 \sum_{k\ge2}q^{-k}L^{10}_k h_{10}\le 99 h_{10}.
$$
The [clipping proof](../returns/clip/README.md#transferring-a-short-estimate) uses only the four-child source, nonzero incoming symbol and at most three exits of the arm for possible stops. All remain true here. On the new intercepts the [comparison](repeat.log) gives the two upper bounds 45.952488 and 53.844264 on the short expression divided by $U$. The reverse bound $U/h\le0.045782$ on continuing rows gives the second inequality since $40\cdot54\cdot0.045782<99$.

The tail beyond 230,000 is below 0.000074, so a middle-interval factor of 0.0036 from 30 to 230,000 would suffice in this weight. At zero score **more than $1/3729$ of ten-path completions** have a next ten-path completion in that interval. Indeed divide that range by $b=350500$. Then
$$
0.9963+99\max(q^{30}/b,q^{230001})<r=0.99658194,\qquad br^{3729}<1,
$$
so the [gap argument](../returns/continuation/README.md#gap-frequencies) applies. The [smaller interval through 20,000](../returns/clip/README.md) for $E_{9,6}$ remains the shorter of the two tests. These statements involve different stopping rules and weights.

## Replay

Use Bash, GNU core utilities, GNU C++17, OpenMP and Python 3.11 or later on a little-endian machine. Allow about 3 GiB RAM, plus 510,099,500 bytes if saving the new table. Supply the canonical [walk](../returns/degree.md#replay) and [full five-site refit](../shell/full.md#replay) as `walk.txt` and `five.bin`. For the additional checks export the raw 32-mesh proposal from the [29-step sweep](../returns/coupled/audit/README.md). Run from this directory with new output paths.

~~~sh
EXPORT_TEN="$PWD/ten.bin" bash replay.sh walk.txt five.bin
python3 -IB rates.py
EXPORT_PROPOSAL="$PWD/proposal.bin" bash ../returns/coupled/audit/replay.sh walk.txt
bash audit/replay.sh walk.txt ten.bin
bash repeat.sh walk.txt ten.bin proposal.bin
~~~

The [main replay](replay.sh) regenerates both catalogs, checks input and verifier digests, and compares all passes against the [recorded output](verified.log). Omit `EXPORT_TEN` to check (1) without saving a table. The final table has SHA-256 `56888f53b741bf842900f4dd48c159456f2667a6c6a5da5622c3299e1fcd7b0b`. The [rate check](rates.py) handles the scalar implications, including those conditional on the clip comparison.

The [additional replay](repeat.sh) uses a [second implementation](../paths/review/sweep.md) of the ordinary and degree-sum-eight inequalities, rescaled to millionths. Its minimum integer margins are 0 and 19,641,416,900 in units of $1/(16000000\cdot10^8)$. It also checks the new comparison with the terminal proposal. The [independent nine-path sweep](audit/README.md) checks the new inequalities on the final table. It reconstructs the grid and verifies all 297,476,004 parent cells, including a separate arbitrary-precision check of the tightest cell. The five-site tests in this refit still rely on the main verifier.

### Separate check of geometry and counts

The [forward check](forward.py) uses the [fixed-coordinate history implementation](../signed/review/reconstruct.py) and enumerates six-, seven- and eight-element subsets of the ambient visible sphere. It checks whether a past leaves all four arms and the chosen sites intact. It neither imports the maximal masks nor uses the catalog generator's arm frames. It reconstructs every eligibility decision and the actual successor symbols.

For the partition functions it instead enumerates the occupied shell sites. Each arm not touching those sites and not already deleted contributes a factor of two. For an exponential at $x=j/200$, bracket $\exp(x/2^{32})$ between $1+x/2^{32}$ and $1/(1-x/2^{32})$, then square 32 times with outward rounding to multiples of $2^{-96}$. This verifies the 28,465 source indices and all 113,860 optional arm indices individually.

For each incoming symbol and omitted arm, associate a bit with each reconstructed entry. For a given arm and available exit set, a union over subsets flags all entries whose required exits fit. Intersect the four bit sets for each choice of four successors and sum the populations. This recovers the complete count of 241,181,776 compatible comparisons without constructing support lines. The [output](forward.log) verifies the discrete inputs and coverage counts.

~~~sh
python3 -IB catalog.py > nine.txt
python3 -IB forward.py walk.txt nine.txt
~~~

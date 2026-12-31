# Shorter intervals between shared turns

At activity one use the [physical stationary law](../../../physical/stationary.md) and the two events [at nine](../shell/full.md) and [at ten](../ten/README.md). Write $e_9,e_{10}$ for their frequencies, with the six-site condition understood. At score zero **$e_{10}>1/60122$**. Among completions of the indicated event the following fractions must reach the next completion of that same event in the given interval.

| Event | Gap in edges | Additional condition | Fraction greater than |
|---|---|---|---|
| $E_{9,6}$ | 30 to 18,000 | None | $1/3646$ |
| $E_{10,6}$ | 30 to 205,000 | None | $1/3652$ |
| $E_{9,6}$ | 4 to 16,700 | $G>1.0002110777$ and $5F>7L$ | $1/233$ |
| $E_{9,6}$ | 4 to 19,000 | $G>1.088252681252$ and $5F>7L+2$ | $1/1161$ |

The last two rows use the [complete-turn product and degree counts](../returns/whole/excess.md). These conditions are simultaneous. Strong spatial mixing at one remains open.

## Reward a sampled pair

At a nine-path source the common odds bound has a direct proof. Freeze the exterior and let $W$ be the unblocked visible sites. With $N_i$ the actual exit sets, the ratio of counts for a vacant versus occupied source is
$$
\sum_{A\subseteq\{0,1,2,3\}} 2^{-|W\cap\bigcup_{i\in A}N_i|}.
$$
Only the second shell can be blocked by this exterior. All arms see the same shell since earlier sibling deletions affect the opposite parity. Enlarging $W$ decreases the displayed ratio weakly, so the full shell gives a lower bound even after averaging with the occupied-source counts as weights.

Take the two-edge blocks of the [ten-path proof](../ten/README.md) and reward just the sampled pairs in $E_{9,6}\setminus E_{10,6}$. Each such pair starts at an exempt source. A block can cover at most one such start since the arm after it has at most three children. Thus $c=1.0000273$ works because $0.999850c<q_{10}^2$, where $q_{10}=0.99993865$. Ordinary penalties still count only ten-path events. Taking the same entropy bound gives
$$
\sigma+(e_9-e_{10})\log c-e_{10}\log40\le\log q_{10}.
$$
The counts are pathwise, so a rewarded pair may cross a block boundary. Now $e_9>1/5258$ at zero score and $(40q_{10}^{60122})^{5258}<c^{60122-5258}$, as required.

## Where to compare heights

A completion may begin on the second edge of an exempt block. Keep the pending event separately from the numerical flag. A completion must end on an ordinary edge since its source is outside the exempt set and its arm cannot start a block. That arm sends flag zero. Thus the [prefix estimate](../returns/continuation/README.md) holds for both events with their own first-return operators, flag-zero heights $U$ and rates $q$ equal to $q_9=0.99929867$ or $q_{10}$.

Use only starts in the following set $A$. Require some two-edge continuation and a possible endpoint row of a shared turn. The checker traverses the walk from row zero and allows a turn from any reachable row with nonzero incoming symbol and at least four legal exits. Continue by any legal exit pointing in the source frame along a distinct legal arm. This includes every completion for either event. There are 76,554 potential rows and 76,551 after removing rows that cannot continue for two edges. Actual continuation remains necessary.

Let $L_k$ sum first returns of length $k$ retaining endpoints in $A$. Restricting the starting set to $A$ costs a uniform constant for the first waiting time by the prefix estimate. In the [gap proof](../returns/continuation/README.md#gap-frequencies), remove the last two edges so each earlier completion has a continuation. Start iterating the tilted bound after the first completion, absorbing its unweighted waiting sum and one count factor into the constant. The same argument preserves the mixing criterion since every subsequent completion except possibly the last lies in $A$. Consequently for a bounded uniformly positive weight, a factor $R<1$ after dividing selected gaps by $b>1$ forces a fraction greater than $1/n$ at zero score if $bR^n<1$. No inclusion of first-return sets for different stopping rules is used.

## The short return

Write $h$ for the unnormalized [terminal proposal](../returns/coupled/audit/README.md), $r_0=0.9963$ and $J=R_{\le29}h/r_0$. Here $R_k$ retains all endpoints. The short proof allows continuation at every possible stop, so works for either event. Its minimum slack $9132284/(10000\cdot2^{22})$ exceeds $18(r_0-r)$ for $r=0.996288$. Thus $R_{\le29}h\le rh$ since $h\le18$.

On $A$ the [integer check](transfer.cpp) gives $J\le43.903496U$ for the five-site table. The same estimate applies to the ten-path table. Its [refit](../ten/refit.cpp) starts from the five-site table and only raises intercepts. The ordinary repair adds a positive increment on a failure and each two-edge repair takes a componentwise maximum. The check below works independently of either event's shell thresholds.

Put $s=\sum_i t_i$, $p=P(s)$ and $t=T(s)$. Let $D_{i,v}$ be child intercepts of $h$ at integer slopes $v$ from 0 to 63. If no completion is possible in two steps, use every slope. Otherwise use $v\ge52$. In either case
$$
 J\le p\left(\sum_{i\text{ actual}} D_{i,v}+vs\right).
$$
An arm with no possible immediate stop contributes at most $h_i$ before multiplication by $p$. An arm with a possible stop has at most three exits and cannot start a pair, so its contribution is at most $54p_i/r_0$. Here $p_i\ge1/9$ and $t_i\ge p_i+p_i^2/2\ge19p_i/18$. Hence $54p_i/r_0\le52t_i$.

For $v=52,63$, $a$ an upper bound on actual child count, and $b_0=0.693148$, use also
$$
 J\le \frac{p}{u}\left(\frac12\sum_{i,x\text{ legal}}D_{ix,v}+v(ab_0-s)\right).
$$
Use $u=1$ without a possible stop in two steps, $u=r_0$ otherwise. Apply the preceding bound at a nonstopping arm and use $p_i\sum_x t_{ix}\le b_0-t_i$ by binary entropy. On a stopping arm apply the terminal lines directly to its exits and divide by $r_0$. These estimates add over the actual arms.

Sort legal child degrees $d_i$ in decreasing order. With $a$ actual children the source odds are at most the product of the largest $a$ values $2^{d_i}/(1+2^{d_i})$. A possible immediate completion requires four children and allows capping the fourth factor at $8/9$. On each [mesh cell](../audit/grid.py) test these upper bounds against the lower endpoint occupation bound. For the ordinary case take the largest feasible count and at each slope sum that many largest child intercepts. For a possible stop use four. Maximize over the two cases and also use $J\le h$.

On $A$ set $h_*=\min(h,43.905U)$. The [five-site](../returns/clip/README.md) and [ten-path](../ten/repeat.log) comparisons give $U/h\le0.045782$. Since $r_0(43.903496)<r(43.905)$, the two bounds on the short sum give the first inequality below. Positivity and the prefix estimate give the second.
$$
 L_{\le29} h_*\le r h_*,\qquad
 \sum_k q^{-k} L_k h_*\le B h_*,\qquad B=40(43.905)(0.045782).
$$
For gaps 30 through $m$ divided by $b$, let $x=\max(q^{30}/b,q^{m+1})$. The short contribution $y$ in units of $h_*$ already uses at least $q^{-2}y$ of the second budget. Thus the total is at most $y+x(B-q^{-2}y)\le r+79.406x$. The [scalar check](rates.py) proves the first two rows with $(b,R)=(284400,0.99656140)$ and $(289300,0.99656198)$ respectively. A uniform bound of $0.0036$ in this weight on lengths 30 through 19,300 for nine paths or through 220,000 for ten would suffice for mixing. These middle estimates are open.

## The product thresholds

For nine paths write $H=p\sqrt Z$, $Z=\sum_i p_i$, for the fresh complete-turn height. In a walk row with $d$ legal children,
$$
\max\{0.72s,(1-2p)/(1-p)\}\le Z\le s-0.38s^2/d.
$$
The lower bounds are the [chord and vacancy bounds](../returns/whole/excess.md). For the upper bound use $1-e^{-x}\le x-x^2/2+x^3/6\le x-0.38x^2$ for $0\le x\le\log2$, then Cauchy–Schwarz. The right side increases over the cells in use.

The same scan on $A$ gives $H/U\le5.083$ and $U/H\le2.446$. This replaces 1240 by 498 in the discounted bound. With $X_\tau$ as in the [excess argument](../returns/whole/excess.md), the uncharged part has factor at most $\tau$ by the prefix-free path identity. For length $k$,
$$
 q_9^k X_\tau\le0.965.
$$
Indeed lengths two and three have zero excess. For longer returns $G\le1.235440^{k-2}(0.741264)$ from the last two ancestors, and $1.1153\tau^2>1$. Test the upper bound for $G$ at the right and $q_9^k$ at the left of each of the integer ranges 4 to 34, 35 to 44 and 45 to 51. Thereafter $q_9^{52}<0.965$.

Divide only returns satisfying $q_9^k X_\tau>0.965/b$ by $b$. They necessarily meet the corresponding product, degree and length restrictions in the table. The total factor is at most $\tau+498(0.965)/b$. For $\tau=0.947,0.9878$ use $(b,R)=(117600,0.951087),(564000,0.988653)$ respectively. Apply this strict selection directly on limiting trees after passing the continuous comparisons to the limit. This proves the final two rows. In the same order, either uniform excess bound $0.0521$ or $0.0113$ in weight $H$ over lengths 4 through 19,000 would suffice for mixing, since the remaining tail costs at most $498q_9^{19001}$. Both are open.

## Replay

From this directory use the canonical walk, five-site table and raw proposal from the [clip calculation](../returns/clip/README.md).

~~~sh
bash replay.sh walk.txt five.bin proposal.bin
~~~

The [recorded output](verified.log) checks the new comparisons and rational implications. The earlier walk, pressure, reverse comparisons and 29-step sweep are inputs.

As in the earlier excess proof, retain cells from index 6 through $\min(139d,694)-1$. With $m$ the largest child degree, omit cells disjoint from $[33/(33+65\cdot2^{d-1}),2^m/(1+2^{m+1})]$ using outward bounds. A nonleaf child has vacancy at least $33/65$ and every other child at least $1/2$. Use both endpoints of the enclosing $t$ interval for the minimum of concave $U$. For its maximum add $52/16$ times interval width to that minimum. The lower envelope is built from increasing slopes by deleting lines whose crossing positions fail to decrease. For $h$ use any of its upper lines at the right endpoint. In the short bounds take upper $p$, upper $s$ for positive signs and lower $s$ for negative signs. All divisions of bounds round outward. The squared comparisons use signed 128-bit products below $10^{36}$. Other products fit signed 64 bits, with the evaluated child line capped by its slope-zero bound of 90 in the ordinary case and by $90+52(4b_0+0.005)$ otherwise.

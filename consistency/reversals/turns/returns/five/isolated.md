# A zero-score path would have to alternate run types

At activity one, read the actual number of children on a [stationary physical path](../../../../physical/stationary.md). Call a vertex full if that number is five. Record the following events on the **outgoing step of the first nonfull vertex after a run**. Require a nonfull vertex immediately before the run too.

* $I$ follows a run of exactly one full vertex.
* $B$ follows two through six full vertices with occupation in $[0.032,0.418]$ at the second full vertex. This is the event $B_6$ in [the bounded-run test](windows.md).

Ignore other steps when reading the letters $I,B$, but measure gaps in the original steps. A change $I\to B$ means consecutive letters of this restricted sequence. A repetition $I,I,B$ gives one such change starting at the second $I$.

**Theorem.** The following are necessary frequencies per original step at score zero. Each upper limit on distance includes its endpoint. The two change bounds need not use the same sample of runs.

| Event | Frequency greater than |
|---|---:|
| $I$ | $1/2229$ |
| $I\to B$ at distance at most 1602 | $1/6227$ |
| $B\to I$ at distance at most 12451 | $1/12454$ |

The two directions have the same frequency without a time limit. In particular a stationary mixture of paths each avoiding one of the two letters cannot have score zero. The bounds do not imply a deterministic cap on every gap.

## Isolated full vertices

Use the walk and the three flags of [the pressure argument](pressure.md#the-path-estimate-behind-1), counting the preceding consecutive full vertices up to two. The new height $H_I$ satisfies
$$
 \delta_I^{\mathbf1_I}p_s\sum_i H_I(i)\le q_I H_I(s),
 \qquad \delta_I=0.41,\qquad q_I=0.9996.
$$
The indicator is one exactly at a nonfull source with flag one. For a nonfull source all children have flag zero. For each slope use up to the four largest legal intercepts at that flag. If the walk has all five exits, also test an actual full source using all five children. Their flag is one if the incoming flag is zero, two otherwise. There is no discount for a full source.

[The integer calculation](isolated.cpp) uses the [same tangent test](../coupled/README.md#tangent-test-over-the-entire-continuum) with 16 slopes, mesh 16 and intercept unit $2^{-24}$. It rounds the upper coefficient of the child sum up again after multiplying by $\delta_I^{\mathbf1_I}/q_I$. The child intercepts plus the slope term are at most $(5\cdot12+15\cdot3.5)2^{24}<2^{31}$. Products and proposal rescaling use signed 64-bit arithmetic. Every input intercept is checked between $\lfloor 2^{24}/10000\rfloor$ and $12\cdot2^{24}$. After 24 rescaled proposals the fit raises violated intercepts with a margin of 32 units. The [final simultaneous pass](isolated.log) checks every line of the immutable table on all 359,225 rows, independently of convergence.

The ordinary mass of paths avoiding $I$ is therefore at most a constant times $q_I^n$. The log-sum inequality gives $\sigma+\Pr(I)\log\delta_I\le\log q_I$. The stated frequency follows from $q_I^{2229}<\delta_I$.

### Consequence for the joint entry and exit operators

At nonfull vertices take
$$
 W=\min\{H_{I,0}, H_{I,1}/\delta_I,H_{I,2}\}.
$$
Every nonfull source sends fresh flags, so $p_s\sum_i H_{I,0}(i)\le q_I W(s)$. Along the run all subsequent full steps are undiscounted. At the next nonfull vertex the arriving height is at least $W$ except after one full vertex, when it is at least $\delta_I W$. Summing over the prefix-free exits of [the joint calculation](crossings.md) proves
$$
 q_I^{-1} T_0 W+\delta_I q_I^{-2}T_1 W
 +\sum_{l\ge2}q_I^{-(l+1)}T_l W \le W .
$$
Thus including direct nonfull-to-nonfull steps with arbitrary runs of length at least two still gives exponential decay if isolated full vertices are excluded. The new height differs from the square-root height of the joint calculation. Conversely, paths made of $T_0,T_1$ alone have no full pairs and decay by the original pair test. These estimates leave the cost of interleaving the two families open.

## Switching the two heights

Take $H_B$ from [the end-of-run charge](windows.md#moving-the-charge-to-the-end-of-a-run) with $q_B=0.9980472$ and $\delta_B=0.723756$. Keep both event records on the path. Either event resets both records at the child. On these fresh children
$$
 H_B/H_I\le U=2.689369,\qquad H_I/H_B\le V=1.332141 .
$$
Indeed the fresh $H_B$ is the geometric mean of fresh pressure heights three and five with exponents $200/801,601/801$. The factor for an unfinished run is one. [The comparison](switch.cpp) covers $3/128\le t\le89/128$ in cells of length $1/128$, containing $1/33\le t\le\log 2$ since $e^{0.694}>2$ by the first six terms. All three functions are nondecreasing. Use right endpoints in numerators and left endpoints in denominators. Bound the geometric mean by the weighted arithmetic mean in the forward comparison and do the same for the reciprocals in the reverse comparison. In units of $2^{-24}$, each value is bounded by $12\cdot 2^{24}$. Forward products fit signed 64 bits, reverse products are below $10^{26}$ and use signed 128 bits.

Wait for letter $I$ in height $H_I$, or $B$ in height $H_B$. Switch on the requested letter only. On an $I$ switch the outgoing multiplier can be $\delta_I/U$ with rate $q_I$, and on a $B$ switch it can be $\delta_B/V$ with rate $q_B$. This follows by changing the child heights in the two inequalities. Use multiplier one otherwise. Every change of letter causes a switch, up to an initial discrepancy of at most one. The same letter repeated leaves the system waiting for the opposite letter.

For either directed change $E\to F$ put $f$ equal to its frequency and $f_{>d}$ equal to the frequency with distance greater than $d$. Set $C=UV/(\delta_I\delta_B)$. For $q_I\le u<1$, at zero score,
$$
 f\log C \ \ge\ \log(1/u)+(d+1)f_{>d}\log(u/q_F). \tag{1}
$$
To see this, divide every edge multiplier by its active rate and telescope heights. The resulting path sum is uniformly bounded. In any finite word the two switch counts differ by at most one. On the interval after $E$ up to and including the next letter $F$ the rate is $q_F$. Each indicated long gap supplies at least $d+1$ such steps, disjoint over these changes. Use $u$ for the remaining steps. Apply the log-sum inequality conditional on the initial tree, divide by path length and pass to stationarity. The expected number of directed changes wholly inside a word of length $n$, divided by $n$, tends to the sum over distances $j$ of their individual frequencies by the factors $(1-j/n)_+$. This also proves equality of the two unrestricted frequencies. Initializing both records fresh affects a bounded number of letters and gaps. These arguments need no ergodicity.

For clarity about limits, any limiting physical tree admits simultaneous walk labels on all its descendants by diagonal extraction from finite realizations. Each local inequality applies at the limiting occupations themselves, including interval endpoints, because the tests cover the entire legal continuum and all finite geometry stabilizes. After telescoping, bounds are uniform in the lift and use only the observed degrees and occupations. There is no need to choose stationary hidden labels or pass a discontinuous switching rule through a weak limit.

Whenever $Cu^n<1$ and $(u/q_F)^{d+1}>C$, (1) implies $f-f_{>d}>1/n$. Take $u=q_I$ for $I\to B$ and $u=0.9998$ for the reverse. The [scalar checks](switch.py) use exact rational powers.

## Replay

With the canonical walk and the [exported pressure tables](failure/README.md#replay), run `bash switch.sh walk.txt prices` in this directory to reproduce both [the isolated fit](isolated.log) and [the switch bounds](switch.log). To check the isolated inequality alone, run `bash isolated.sh walk.txt`.

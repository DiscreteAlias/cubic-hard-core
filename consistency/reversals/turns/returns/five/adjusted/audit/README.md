# A direct check of adjusted pair returns

For the [adjusted heights](../README.md) at activity one, the last step admits the following stronger bounds. The test uses the same after-state intercepts and the same fresh height as the original fit. The graph root is excluded. All physical nonroot occurrences with the prescribed walk row and either inherited flag are covered, including the first nonroot occurrence in row zero.

| Horizon | $\eta$ | $A$ | $D$ in $Jg\le\eta D h$ | Minimum slack for the after intercepts in units of $2^{-24}$ |
|---:|---:|---:|---:|---:|
| [1](result1.log) | 0.9400 | 1.947889 | 1.637818 | 1 |
| [6](result6.log) | 0.9738 | 1.962473 | 1.416076 | 6 |
| [7](result7.log) | 0.9738 | 1.978519 | 1.420590 | 9 |
| [8](result8.log) | 0.9875 | 1.768515 | 1.347260 | 9 |
| [9](result9.log) | 0.9970 | 1.685933 | 1.311579 | 10 |

The [checker](direct.cpp) with [shared chord routines](direct.hpp) reads the canonical walk, the first pressure table and the proposed intercepts. It verifies $h\le g\le Ah$, $R_{\le k}g\le\eta g$ and $Jg\le\eta D h$ from those inputs. It uses the [physical walk inclusion](../../../../audit/README.md#checking-rejected-steps-directly-in-the-quotient) and the [common exterior bound](../../pressure.md#the-cost-of-the-common-exterior). The discounted tail and gap conclusions also require the [first pressure inequality](../../pressure.md#the-path-estimate-behind-1) for $h$.

## How the marked comparison changes

Let $B=2^{24}$, $s=\sum_i t_i$, $P(s)=1/(1+e^s)$ and $T(s)=\log(1+e^{-s})$. An intercept vector $w$ represents $\min_j(w_j/B+jt)$ for $0\le j<16$. For a given source option, put
$$
 H(s)=\min_j(A_j+jBs),
$$
where $A_j$ bounds the sum of the applicable child intercepts at slope $j$. This bounds $B$ times the child sum at the actual child occupations. For each parent slope $i$, the checker bounds
$$
 F(s)=P(s)H(s)/a-\mu iB T(s).
$$
On a marked source take $a=\eta$. First use $\mu=1$ to obtain ordinary upper intercepts for $Jg/\eta$. Separately use $\mu=D$ and compare the resulting intercept at every $i$ to $D w_i$ for the old after height $h$. This second test gives $Jg/\eta\le D h$ while allowing the full slope $Di$ throughout the interval.

All marked sources have five actual children and send the after flag to all five. Their child intercepts are those of the proposed after height. At horizon one only, the height at unmarked after states is $h$, still bounded above by those proposed lines. The verifier checks both old after records agree, and that every proposal dominates the old after vector.

Start the horizon recursion at zero on both flags. At every positive horizon include the marked option just computed for the after flag. Each unmarked option uses $a=\mu=1$ with the previous horizon at the children. A nonfull source sends fresh and either takes all legal children or, for five legal children, tries every omission of one. Take the largest intercept sum per slope. Nonnegativity covers all smaller subsets, and a zero horizontal sum already gives a zero bound. A full source sends after and uses all five children. A fresh full source can continue everywhere. An after full source can continue only outside the marking band. Taking the maximum of the applicable upper intercepts at each slope proves by induction that the vectors bound $R_{\le l}g/\eta$ at horizon $l$. In particular a mark pays the factor $1/\eta$ exactly once and never resets the preceding-full flag.

At the final horizon the after intercepts must be at most the proposed ones. At horizon one this comparison is needed only on marked starts. Compare fresh outputs against $Ah$ and proposals against $Ah$ on after states. For these two comparisons it suffices to use the same slopes and $t\ge\lfloor0.03 B\rfloor/B$, since $A\ge1$ and $p\ge1/33$. For the one-step proposal use $t\ge\lfloor0.12B\rfloor/B$ on the marking band, by $t\ge p+p^2/2$. The fresh height itself is $Ah$.

## Coverage

The [grid](chord.py) covers $[0,7/2]$ at width $1/2048$. For $d$ possible nonfull children retain cells up to $0.694d$, rounded outwards, since $\log 2<0.694$. For full rows encode the physical second-shell offsets by $x+7y+49z$. Coordinates in $[-2,2]$ give distinct codes. Count legal shell subsets by the mask of arms they block. A subset blocking $j$ arms contributes one configuration with occupied source and $2^{5-j}$ with vacant source. The resulting occupied fraction rounded up at scale $10^9$ bounds $P$ from above, by the unblocked common exterior comparison. Discard a leading cell only if its lower bound on $P$ exceeds that cap.

The grid encloses $e^{-s}$ by the alternating partial sums through 43 and 44, whose remaining terms decrease. It maps the endpoints by $u\mapsto u/(1+u)$ and rounds $P$ outwards at scale $10^9$. Bound $T$ below by $2\sum_{j=1,3,\ldots,37}y^j/j$ with $y=e^{-s}/(2+e^{-s})$, using downward rounding at scale $2^{80}$. The possible marking cells are 1404 through 4179, numbered from zero. The checker confirms that all interior cells stay inside the closed band $[0.115,0.335]$. Both boundary cells are included for possible nonmarking too.

## Locating the maximum

On a piece with child slope $j$, the derivative of $F$ equals $P/a$ times
$$
 G=(j+\mu ia)B-(1-P)H.
$$
The function $H$ is nonnegative and nondecreasing, with nonincreasing slopes. Thus $G$ is nonincreasing, including across switches. At a tie any minimizing $j$ gives a value between the one-sided limits. A nonnegative lower bound on $G$ at a grid node allows keeping the right interval. A nonpositive upper bound allows keeping the left interval. In both cases retain the node itself. Bisect until one cell remains.

At integer $x=Bs$ the lower envelope is exact. Insert lines in decreasing slope order. A new line of slope $j$ first beats or ties a retained line of slope $i>j$ at $\max(0,\lceil(A_j-A_i)/(i-j)\rceil)$. If that point is no later than the retained line's first node, remove that line and repeat. Earlier nodes remain unchanged.

If the sign cannot be determined, the width of the enclosure of $P$ at the node is at most $2/10^9$. On the right, $G$ can be positive by at most $2H(s_{\rm node})/10^9$. On the left the analogous bound holds for $-G$. Integrating shows that the maximum exceeds the node value by at most
$$
 (7/2)\cdot(1/2)\cdot(2/10^9)\cdot122.5 B/0.94 < 8.
$$
The checker uses the cell immediately to the right, including the node, and adds eight integer units.

## A chord upper bound on the final cell

Let $F_j$ use just the child line $A_j+jBs$. Then $F\le F_j$ and
$$
 F_j''=P(1-P)\big[(1-2P)(A_j+jBs)/a-2jB/a-\mu iB\big].
$$
For cell width $b$ let $p_+$ bound the left endpoint probability from above, with $p_+\le1/2$. Put $c=Bp_+(1-p_+)b^2/8$. The excess over the chord is at most $(2j/a+\mu i)c$, since the second derivative is bounded below by $-8(2j/a+\mu i)c/b^2$. Thus $F_j$ lies below the line interpolating the two corrected endpoint values
$$
 V_j-\mu i U,\qquad V_j=P(A_j+jBs)/a+2jc/a,\qquad U=BT-c.
$$
Round $P/a$ up at scale $2^{32}$. Round the product and the per-slope correction up at scale eight, and $U$ down at scale eight.

Use the minimizing child slopes at the two ends. The minimum of their two upper chords is still an upper bound. Its maximum occurs at an endpoint or an interior intersection. The common interpolated $U$ cancels when locating the intersection. With the left slope named first, let $d$ be the second minus the first rounded $V$ on the left and $e$ the first minus the second on the right. The code checks $e\ge0$. If both differences are positive the intersection has weights $e/(d+e)$ and $d/(d+e)$. Round its interpolated $V$ up and $U$ down. For all evaluations round the nonnegative subtracted term down. Maximize with zero and finally round up to integer intercepts.

Every input line is checked between zero and $14B$, so $A_j+jBs\le(5\cdot14+15\cdot3.5)B<2^{31}$. Grid probability products fit signed 64 bits. The rounded $V$ in eighths is checked at most $14B\cdot8$, so even the intersection numerator plus rounding fits signed 64 bits. Derivative comparisons with millionth slope multipliers use signed 128 bits.

## Consequences for gaps

Use $Q=0.9925$. A first-completion prefix up to the marked source uses only unmarked steps. Summing the prefix masses normalized by $p_s h_i/(Qh_s)$ gives at most one. Paying $Jg\le\eta D h$ at the marked source gives
$$
 \sum_{l\ge1}Q^{-(l-1)}R_lg/g\le\eta D.
$$
At unmarked starts all waits have length at least two. A sum $y=R_{\le m}g/g$ spends at least $y/Q$, so the full factor is at most $(1-Q^{m-1})y+Q^m\eta D$. For the seven-step height, a uniform bound **$R_{\le500}g/g\le0.991077$** would suffice for strong spatial mixing. This exceeds the proved seven-step bound by 0.017277. A separate upper bound of that size on lengths 8 through 500 would be a stronger requirement.

For the frequency calculation discount gaps $k+1$ through $m$ by $1/b$. Put $x=\max(Q^k/b,Q^m)$. At an unmarked start, the short part $u\le\eta$ leaves at most $x(\eta D-u/Q)$ for the discounted remainder. Thus $r=\eta[1+(D-1/Q)x]$ suffices when $x<Q$. For $k=1$, use $u=0$ and $r=\eta\max(1,Dx)$ instead. These factors cover marked starts as well. The [adjusted return argument](../README.md) at zero score gives a selected fraction greater than $1/N$ whenever $b r^N<1$. The [exact comparisons](cuts.py) check the following values. The threshold column gives sufficient upper bounds on the cumulative sum $y$ in the indicated height. It does not assert these bounds hold.

| Weight | Gap range | Sufficient $y$ | Necessary fraction greater than | $b$ |
|---:|---:|---:|---:|---:|
| 1 | 2–66 | | $1/8$ | 1.63 |
| 6 | 7–500 | 0.991181 | $1/218$ | 41 |
| 7 | 8–450 | 0.986855 | $1/263$ | 28.1 |
| 7 | 8–500 | 0.991077 | $1/219$ | 41 |
| 7 | 8–700 | 0.998056 | $1/203$ | 79 |
| 8 | 9–500 | 0.992334 | $1/783$ | 40.6 |
| 8 | 9–550 | 0.994778 | $1/568$ | 59.2 |
| 9 | 10–800 | 0.999271 | $1/2626$ | 385.6 |
| 9 | 10–1000 | 0.999838 | $1/2521$ | 716 |

## Replay

Use the accepted after intercepts in row order, 16 native signed 32-bit integers per row. The [hashes](proposals.sha256) identify the little-endian files. From this directory, give the canonical walk and pressure directory to the [adjusted replay](../replay.sh), then run the independent checker.

~~~sh
EXPORT_HEIGHTS="$PWD/proposals" bash ../replay.sh walk.txt prices
bash replay.sh walk.txt prices proposals
~~~

If the five compact tables have already been exported, only the second command is needed. Optional final arguments select horizons, for example `bash replay.sh walk.txt prices proposals 7`. The [rational comparisons](cuts.py) read all saved logs and verify the [gap fractions and arithmetic allowances](cuts.log).

## Combining the two audits

At zero score the [three letters](../patterns.md) must satisfy the following bounds per original step. The triple has disjoint defining histories within it, with span measured from the isolated-run exit to the bounded-run exit.

| Pattern | Span at most | Frequency greater than |
|---|---:|---:|
| $G$ | | $1/2214$ |
| $G\to B$ | 4776 | $1/5047$ |
| $B\to G$ | 5107 | $1/12396$ |
| $I\to G\to B$ | 6599 | $1/16014$ |

Use the [exact length argument, switch comparisons and resets](../separated.md) with $D=1.420590$ and $\epsilon=10^{-6}$. For $G\to B$ take $(q_G,a_{\rm gap},C_0)=(0.99905,17.693,1.384688)$. For the other rows take $(0.99863,20.805,1.385271)$. Here $C_0$ caps the gap height relative to $h$ at strictly positive age. The two prices apply in separate estimates for the same events.

Put $z=1/q_G$ and $x=\max(Q^7z^8/a_{\rm gap},Q^{500}z^{501})$. The [integer tests](combined.py) verify
$$
 \eta\max\left(z,Dx,\max_{2\le j\le 7}(z^j+x(D-Q^{1-j}))\right)+\epsilon<1,\qquad z\eta D+\epsilon<C_0 .
$$
These give the gap inequality, including the reset to age 500 when leaving $I$. Replace the earlier cap 1.57937 by $C_0$ in both comparisons into the gap mode. For the triple this gives
$$
 C=\frac{a_{\rm gap}\cdot3.078345\cdot1.039627\cdot1.949565\cdot C_0}{0.723756\cdot0.41}.
$$
For both pairs use $C=a_{\rm gap}\cdot3.078345\cdot1.162171\cdot C_0/0.723756$. For each span $d$ and denominator $n$ the tests check $Cu^n<1$ and $C(v/u)^{d+1}<1$ with $(u,v)=(q_I,q_G)$ except for $G\to B$, which uses $(q_G,q_B)$. The [same count argument](../separated.md#separating-the-histories-of-a-triple) then applies. Keeping alternate short triples gives disjoint histories even across the sample, at limiting expected rate greater than $1/32028$. The [output](combined.log) includes the single-letter test $a_{\rm gap}q_G^{2214}<1$.

The [119-site region](../../eight/corner.md) has $R_8g_7/g_7>0.032334623761$ and zero earlier mass. It disproves even the revised separate budgets of 0.013055, 0.017277 and 0.024256 for this height. The cumulative thresholds remain open. A [joint estimate in the same seven-step height](../../eight/joint.md) includes 0.35875 of the eighth term alongside all earlier returns at the 500-step threshold.

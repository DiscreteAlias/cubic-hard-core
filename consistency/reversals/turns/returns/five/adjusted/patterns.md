# A gap and two different runs in a bounded time window

An [independent comparison](separated.md) sharpens all four bounds, restricts the triple span to 14,086 steps and separates the histories defining the three letters.

Work at activity one. On a stationary physical path write three letters, all on steps **out of** the indicated sources.

* $I$ is the first nonfull vertex after exactly one full vertex.
* $B$ is the first nonfull vertex after two through six full vertices whose second occupation lies in $[0.032,0.418]$.
* $G$ is a marked pair completion whose preceding marked pair completion was 8 through 500 steps earlier. A mark requires a full vertex immediately after a full vertex with the **current** occupation in $[0.115,0.335]$.

For $I,B$ require a nonfull predecessor before the run. The definitions use actual children. The three letters cannot occur on the same step. The two full vertices of a $G$ may belong to the run later counted by $B$.

**Theorem.** At score zero the following are necessary frequencies per original step. Count an occurrence of $G$ at the later of the two completions. In the two-letter rows keep just $G,B$ and count consecutive distinct letters, measuring distances in the original steps.

| Pattern | Upper limit on span | Frequency greater than |
|---|---:|---:|
| $G$ | | $1/4164$ |
| $G\to B$ | 5026 | $1/7250$ |
| $B\to G$ | 14495 | $1/14501$ |
| $I\to G\to B$ | 19000 | $1/19000$ |

For the last row, count starts $I$ admitting a later $G$ and then $B$ within the stated span from $I$ to $B$. Intervening events are allowed. In fact a greedy scan can count triples with disjoint spans at this lower rate in limiting expected count per step. Their defining histories can overlap. No upper limit on *every* gap follows.

## An edge inequality for a gap in a prescribed range

Use the [seven-step height and marked-step comparison](README.md) with $\eta=0.9738$, $D=1.620430$ and $Q=0.9925$. Put $q_G=0.9992$, $z=1/q_G$ and $d(l)=1/28$ on $8\le l\le500$, one elsewhere. First,
$$
 \sum_{l\ge1} z^l d(l) R_l g \ \le\ r g,\qquad
 x=\max(Q^7 z^8/28,Q^{500} z^{501}),\qquad
 r=\eta[z^7+(D-1/Q)x]<1-0.00005 .
$$
At an unmarked start the short sum $a=R_{\le7}g/g$ contributes at most $z^7a$. It uses at least $a/Q$ of the discounted budget $\eta D$ from (2) in the linked proof. Since $zQ<1$, every longer length costs at most $x$ per remaining budget unit after the tilt. The expression increases with $a\le\eta$ since $x<Q$. At a marked start the only possible length is one.

Keep an age $j$ equal to steps since the last completion, capped at 500. A completion sends age zero and every other step increments it up to the cap. With no previous completion use age 500. Define
$$
 H_{G,0}=g,\qquad
 H_{G,j}=\epsilon h+\sum_{l\ge1} z^l d(j+l)R_lg\quad (1\le j\le500),
 \qquad \epsilon=0.00005 .
$$
Here $h$ is the original pressure height. The series is uniformly bounded by $z\eta D h$ by (2), so $\epsilon h\le H_{G,j}\le1.58h$ for $j>0$. The same formula evaluated formally at zero gives at most $g$ by the preceding strict bound and $h\le g$.

For every actual step, with the updated age at the children,
$$
 (1/28)^{\mathbf1_G}p_s\sum_i H_G(i)\le q_G H_G(s).
$$
At a mark the series pays exactly for the step into age zero, with discount $d(j+1)$. At an unmarked vertex it pays for the child series by shifting lengths one step. The $\epsilon h$ term is sufficient for the child floors because $Q<q_G$. Capping the age preserves $d$ on every subsequent length. The inequality at zero follows by domination with $g$. All heights are uniformly bounded above and away from zero. Thus paths avoiding $G$ contract at rate $q_G$, and $28q_G^{4164}<1$ proves the first row by log-sum.

## Costs at the changes

Use the two [end-of-run heights](../isolated.md) $H_B,H_I$ with
$$
 (q_B,\delta_B)=(0.9980472,0.723756),\qquad (q_I,\delta_I)=(0.9996,0.41).
$$
Keep all records even while waiting for another letter. The following upper bounds concern the **child** reached by the event step. For a change of waiting mode $X\to Y$, write $c_{XY}$ for the bound on $H_Y/H_X$ there.

| Change | Bound | Reason |
|---|---:|---|
| $G\to B$ | $3.844274$ | After the pair, the preceding count is two, the unfinished factor in $H_B$ is at most one and $H_G=g\ge h$. |
| $B\to G$ | $1.58\cdot1.407255$ | A nonfull step sends a fresh flag and strictly positive age. |
| $I\to G$ | $1.58\cdot2.567067$ | The same age and flag conditions apply. |
| $B\to I$ | $1.332141$ | Both records reset as in the earlier switch comparison. |

[The comparison code](joins.cpp) verifies the first three height comparisons before the factor 1.58 on the same 359,225 rows and cells of width $1/128$ as [the earlier comparison](../isolated.md#switching-the-two-heights). The fresh and count-two $B$ comparisons use the weighted arithmetic mean with weights $200/801,601/801$ for a numerator or for the reciprocals in a denominator. All denominators use left endpoints. All numerators use right endpoints.

## Counting switches and completed triples

When waiting for $X$ switch only upon seeing $X$. On this step use the multiplier $\delta_X/c_{XY}$ and otherwise one, always with the current rate $q_X$. Write $\delta_G=1/28$. The child comparisons prove the edge inequality after each switch. Products telescope as in [the two-letter proof](../isolated.md). Any nonstationary initialization affects only a bounded prefix of the event definitions. They all depend on at most 502 steps of past data. Apply the uniform bounds to limiting trees using the same simultaneous walk labels as in the seven-step proof. The convergent series for $H_G$ is evaluated on the limiting tree itself.

For the two-letter cycle use $C=c_{GB}c_{BG}/(\delta_G\delta_B)$. For $G\to B$ take baseline rate $u=q_G$ and rate $v=q_B$ during that gap. For $B\to G$ take $u=q_I$ and $v=q_G$. In either direction, after any occurrence of the first letter the system waits for the other. For distance bound $d$ and claimed denominator $N$, the [scalar check](patterns.py) gives
$$
 Cu^N<1,\qquad C(v/u)^{d+1}<1.
$$
The [two-letter count](../isolated.md#switching-the-two-heights) gives the middle rows.

Finally start waiting for $I$, then $G$, then $B$, and repeat. Take
$$
 C=\frac{c_{IG}c_{GB}c_{BI}}{\delta_I\delta_G\delta_B},\qquad
 u=q_I,\qquad v=q_G .
$$
Within each completed triple the steps strictly after the selected $I$ through the selected $B$ inclusive have rate at most $v$. These intervals are disjoint. Let $M$ count complete triples in a length-$n$ word and $L$ those spanning more than $d=19000$ steps. Incomplete switches at the end cost a uniform constant. The normalized path sum and conditional log-sum at zero score imply
$$
 \mathbb E[M]\log C \ge n\log(1/u)+(d+1)\mathbb E[L]\log(u/v)-O(1).
$$
The [verified powers](patterns.log) give the same two strict inequalities with $d=N=19000$. Consequently $\liminf_n \mathbb E[M-L]/n>1/19000$. Each short triple uses a distinct $I$. By stationarity its start is counted in the claimed bounded-window event, proving the final row without an ergodicity assumption.

Run [the adjusted replay](README.md#replay) and the earlier switch test to check these comparisons. None of the necessary frequencies alone excludes a zero-score law.

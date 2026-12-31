# A stronger price for the same 8–500 gap

The [direct check](audit/README.md) verifies all five heights, improves the marked-step costs and [tightens the joint pattern estimates](audit/README.md#combining-the-two-audits).

Use the same letters, flags and trees as in [the joint pattern proof](patterns.md). At zero score all these lower bounds per original step hold.

| Pattern | Span at most | Frequency greater than |
|---|---:|---:|
| $G$ | | $1/3718$ |
| $G\to B$ | 4968 | $1/6050$ |
| $B\to G$ | 11078 | $1/13328$ |
| $I\to G\to B$ | 14086 | $1/16946$ |

The two-letter counts are directed changes after retaining $G,B$. The last row allows intervening letters and now requires disjoint defining histories within each triple. It also holds in limiting expected count for the modified greedy scan below. The span is from the $I$ step to the $B$ step.

## Exact short lengths

Set $q_G=0.999119$, $z=1/q_G$, $a_{\rm gap}=26.494$, $\epsilon=10^{-6}$. In the gap height use $d(l)=1/a_{\rm gap}$ on $8\le l\le500$, one elsewhere. Keep $Q=0.9925$, $\eta=0.9738$, $D=1.620430$. Write
$$
x=\max(Q^7 z^8/a_{\rm gap},Q^{500}z^{501}).
$$
At an unmarked start each mass $u_l=R_lg/g$ for $2\le l\le7$ contributes $z^lu_l$ and spends $Q^{1-l}u_l$ of the budget $\eta D$. The other lengths cost at most $x$ per remaining budget unit. Since $\sum_{l=2}^7u_l\le\eta$, the tilted return at every start is at most
$$
r=\eta\max\left(z,Dx,Dx+\max_{2\le l\le7}(z^l-xQ^{1-l})\right).
$$
The first alternative covers marked starts. The [rational check](check.py) gives $r+\epsilon<1$ and $z\eta D+\epsilon<1.57937$. The same age construction thus gives the edge price $1/a_{\rm gap}$ for $G$, with $H_{G,j}\le1.57937h$ at every positive age. Keep $H_{G,0}=g$.

## Height comparisons at line intersections

The [knot calculation](check_joins.cpp) covers $1/33\le t\le 7/10$ at all 359,225 rows. Its upper bounds on $H_Y/H_X$ at the child of a switch $X\to Y$ are

| Change | Upper bound |
|---|---:|
| $G\to B$ | 3.078345 |
| $B\to G$ | $1.57937\cdot1.162171$ |
| $I\to G$ | $1.57937\cdot1.949565$ |
| $B\to I$ | 1.039627 |
| $I\to B$ | 2.044252 |

For $G\to B$ use count two, $g\ge h$ and unfinished factor at most one. All other comparisons use fresh lines after a nonfull step. For the two pressure heights entering $B$, bound the geometric mean above by the weighted arithmetic mean in numerators and below by the weighted harmonic mean in denominators. Both means use weights $200/801,601/801$. The harmonic mean is increasing and concave on positive arguments. For weights $v,w$ summing to one this follows directly from
$$
(v/x+w/y)^{-1}=\inf_{s\in\mathbb R}(xs^2/v+y(1-s)^2/w).
$$
Consequently every comparison has a piecewise affine numerator and positive concave denominator. An upper bound at both ends of an affine piece persists throughout by concavity. It suffices to check the endpoints and every knot of each numerator component.

The scan processes slopes from 15 to zero. A new line replaces the previous final line starting at their intersection. Whenever this is no later than the old line's own start, discard that line and try again. This computes the lower envelope, including ties. With $B=2^{24}$ as intercept scale, a test point $Bt=n/d$ has $|n|\le12B$ and $d\le33$. Heights scaled by $dB$ are at most $396B$. Line comparisons use signed 64 bits and the products for the rounded ratios in millionths are below $10^{29}$ in signed 128 bits.

Use the same products of switch costs and the same baselines as in the joint pattern proof. The [direct integer powers](check.py) verify both strict tests for each row. The terminal heights and switch labels are needed only to prove path bounds at fixed trees. Starting all records fresh changes at most a bounded prefix of the letters. For the two-letter rows keep all event records continuously, as in the original proof.

## Separating the histories of a triple

For the last row only, use the following resets when changing waiting modes. Source times count outgoing steps. In each accepted triple write $i,j,k$ for the times of $I,G,B$ respectively.

* On leaving $I$ initialize the gap record at its child with fresh full count and age 500. Until a new mark occurs the age stays 500. The first mark therefore has multiplier $d(501)=1$, then sends age zero as usual. A selected $G$ must have a previous mark $a$ strictly after $i$, with $8\le j-a\le500$ and no intervening mark. Since $i$ is nonfull, $a\ge i+2$. Both marks, including the full predecessor of each, are genuine. The comparison for $I\to G$ allows every positive child age.
* On leaving $G$ initialize the run record at its child with count two and unfinished factor $F=1$. While the current full run continues, the count stays two and $F$ stays one. The first nonfull step also has factor one and resets the count to zero. These steps satisfy the [end-of-run inequality](../windows.md#moving-the-charge-to-the-end-of-a-run) because the continuation multiplier is at least one and the nonfull step has multiplier one. Hence the accepted $B$ has a nonfull predecessor $b>j$ before its entire run. The comparison for $G\to B$ already allows $F=1$ with count two.
* On leaving $B$ wait for $I$ with count zero, as required by the nonfull step.

Thus the defining histories
$$
 [i-2,i],\qquad [a-1,j],\qquad [b,k]
$$
are disjoint and ordered, with $2\le k-b-1\le6$. Only the initial $I$ could use a predecessor outside the observed word, so discard that first triple if needed. The next $I$ has time $i'\ge k+2$. Consecutive triples can share only the nonfull endpoint $k=i'-2$. Keeping alternate short triples gives strictly disjoint defining histories across the sample at limiting expected rate above $1/33892$.

For clarity, the resets apply only in the triple scan. They may skip genuine letters. Each switching step is still charged exactly once in its outgoing mode, with the new record starting at the child. Between switches there is no charge. The same cycle cost
$$
 C=\frac{a_{\rm gap}\,c_{IG}c_{GB}c_{BI}}{\delta_I\delta_B},
 \qquad a_{\rm gap}=26.494
$$
applies, and every step from $i+1$ through $k$ uses rate at most $q_G$. For $M$ complete triples and $L$ with $k-i>14086$ the path bound and log-sum give
$$
 \mathbb E[M]\log C\ge n\log(1/q_I)
 +14087\,\mathbb E[L]\log(q_I/q_G)-O(1).
$$
Since $Cq_I^{16946}<1$ and $C(q_G/q_I)^{14087}<1$, the limiting lower expected rate of short triples exceeds $1/16946$. Each uses a distinct $I$ whose observed window $[i-2,i+14086]$ admits the stated histories. Stationarity gives the frequency bound for this window event without any assumption that greedy selections are stationary.

## Replay

With the isolated fresh table and pressure tables 1, 3, 5, run

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror check_joins.cpp -o check_joins
./check_joins p1.bin p3.bin p5.bin isolated-fresh.bin
python3 -IB check.py
~~~

The [comparison output](joins.log) and [power checks](audit.log) include tests of the original scalar cuts. The [record enumeration](reset.py) checks [28,928 reachable records and 115,712 transitions](reset.log). It follows a true age and run count alongside the selected triple history. At each transition it tries a nonfull vertex, or a full vertex in both occupation bands, in only the wider band or in neither. Each selected letter must also occur in the original record. The [main replay script](replay.sh) regenerates the required fresh table and runs all three checks, including `python3 -IB reset.py`.

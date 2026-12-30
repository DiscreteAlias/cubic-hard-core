# A direct jump between two states with at most four children

At activity one use the [physical recursion](../../physical/stationary.md), with the prescribed moving frames below the graph root. Let $l$ be the incoming symbol, $y$ the present exit set, $d=|y|$, and $V$ the [ordinary potential](../../feasibility/ordinary.md). Use the following two classes.

* $L$ has $d=4$ and $l\ne0$.
* $H$ has $d\le2$, or $d=4$ and $l=0$, or $d=3$ except when $l=1$ with exit 0 present or $l=3$ with exit 3 present.

Let $J$ be the event that the current row is in $L$ and its **immediate** successor is in $H$. For every stationary law with exit probabilities $a$ and score $\sigma=\mathbb E[H(a)+\log p]$, where $H(a)$ denotes entropy, we have

$$
\sigma-\Pr(J)\log 10\le\log(0.996994).
$$

In particular, **zero score requires $\Pr(J)>1/765$**. On any lift carrying [ordinary occupations](../../joint/README.md), each such step starts at $V\le-145613$ and ends at $V\ge0$ by the [exact star counts](../audit/balls/README.md). It crosses all levels $-145613<h\le0$ in a single step. The expected positive variation restricted to these edges exceeds 190 per step. Stationarity gives the same lower bound for total negative variation, without restricting those downward edges.

This strengthens [exclusion of confinement to full two-balls](../outside.md). Even exempting **every edge touching a five-child state**, including every [one-hole source](../holes/holes.md), cannot remove the required upward jumps. There is no conclusion here about existence of a zero-score law.

## The jump must also occur on consecutive turns

The same stationary law satisfies the following **simultaneous** lower bounds at zero score. The events are nested, so their probabilities should not be added.

| Event | Destination restriction in addition to $H$ | Penalty $\beta$ | $Q$ | Probability exceeds |
|---|---|---:|---:|---:|
| $J$ | None | $1/10$ | 0.996994 | $1/765$ |
| $J_3$ | At most three children | $1/100$ | 0.9984 | $1/2876$ |
| $J_T$ | At most three children and nonzero incoming symbol | $1/100$ | 0.9994 | $1/7673$ |

Since the source is always in $L$, the last event requires two consecutive turns. The incoming edge and the crossing edge are both turns in the moving frame. Consecutive turns may use different coordinate planes. In particular, for the smaller events a four-child straight destination cannot supply the required rise. The argument does not infer that these transitions occur at fixed time intervals.

For each row of the table the general inequality is $\sigma+\Pr(\text{event})\log\beta\le\log Q$. In the two restricted tests use the same low rule and replace the high rule, both in the physical event and in its certified subset, by the indicated intersection. Rows removed from the high rule are neutral. Every step of the proof below then applies with the corresponding penalty, contraction factor and newly computed heights.

## The walk inequality

Use the [memory-eight compiler with extra words](../../../mixing/README.md#which-branches-are-impossible) already used for the stationary space. [Refine the quotient](compile.cpp) to preserve the incoming symbol and multiset of successor classes, counting each occurrence separately. The successor symbol identifies the step. The compiler checks this on every raw transition and verifies the final partition against the original rows. There are 119,123 nonempty raw labels and 29,255 classes. Any omitted subset of legal children is allowed.

Let $H'$ use the test for $H$ with the degree-three exceptions enlarged to check for the special symbol anywhere in the entire **legal** row. Thus $H'\subseteq H$. Set $f=1$ if the preceding row was in $L$ and zero otherwise, starting at zero. Every child receives bit $g=\mathbf1_L$. Use

$$
 s=\sum_{j\in y} t_j,\quad t_j=-\log(1-p_j),\quad
 t=\log(1+e^{-s}),\quad p=\frac1{1+e^s}.
$$

The ordered vacancy identity gives these formulas, with $0\le s\le5\log2<3.47$. For class $i$ and bit $f$, define a height
$$
 U_{i,f}(t)=\min_{0\le k<36}\{D_{i,f,k}+b_k t\},\qquad b_k=(k-9)/8.
$$
All heights are uniformly positive on the physical range and uniformly bounded above. For the first event put $\beta=1/10$ and $I=f\mathbf1_{H'}$. The integer tests prove, for every nonempty actual subset of every legal row,

$$
 \beta^I p\sum_{j\in y} U_{i_j,g}(t_j)\le Q U_{i,f}(t).
$$

The first test proves $Q=0.997$ and already yields $\Pr(J)>1/767$ at zero score. A [second test](direct.md) with an independently enclosed grid checks the same claim directly on individual subsets, and then proves $Q=0.996994$ on a second pass. For each event, both checkers use the same heights. The restricted tests use their stated $Q$ in both checkers.

## Passing to stationary laws

For a path of length $n$ write $K$ for the number of actual $L\to H$ transitions on its $n$ edges. The penalized steps in the iterated inequality count a subset of these, since we process the $n$ strict ancestors and the initial bit is zero. Thus

$$
 \sum_{|\pi|=n}\beta^{K(\pi)}\prod_{k<n}p(x_k)\le C Q^n
$$

with $C$ the ratio of upper to lower height bounds. This is pointwise on the physical space. Even if walk labels are omitted from the space, take compatible labels from a single finite approximant on the required prefix. The last displayed inequality contains no auxiliary labels or bits.

Condition the stationary action on its state and let $b(x)=\mathbb E[a\mid x]$. This preserves the state and edge laws and can only increase conditional entropy. Use $b$ to generate paths, apply the log-sum inequality given the starting state, then integrate. The entropy chain rule and stationarity give

$$
 n\sigma + n\Pr(J)\log\beta
 \le n\mathbb E[H(b)+\log p]+n\Pr(J)\log\beta
 \le \log C+n\log Q .
$$

Divide by $n$ and let $n$ increase. The frequency bound follows from $Q^{765}<1/10$. Also the unpenalized sum of true path weights restricted to paths with $K\le n/765$ is at most $C(Q\,10^{1/765})^n$, which decays exponentially. Paths with more jumps remain unrestricted by this conclusion.

## First integer test

[The proposal](propose.cpp) uses 36 floating-point iterations for the first event and 43 for the restricted events. [The checker](check.cpp) rounds up insufficient intercepts during preliminary sweeps. Its final verification reads every class without modification.

Classify every actual subset as neutral, low or high using $L,H'$. For each class of subsets $c$ let $B_{c,k}$ be the largest sum of child intercepts at slope $k$, with all children inheriting the proper bit. Hence $B_{c,k}+b_k s$ bounds the sum of child heights for every subset in that class. For each case and cell of width $1/200$ choose a single slope by a midpoint comparison. Any choice works if the subsequent checks pass.

At each grid point let $w$ be the maximum of zero and the selected bounds from both incident cells and all cases, including the factor $\beta^I$. Require
$$
 Q U_{i,f}(t(s))\ge p(s)w+0.000008.
$$

These endpoint bounds imply $Q U_{i,f}\ge0.000008$ throughout by concavity in $t$ and monotonicity of $t(s)$, including rows without legal children. For a selected penalized child line $A(s)$ and a parent line $D+bt(s)$, restrict to the interval where $A\ge0$. The difference $F=pA-Q(D+bt)$ is at most $-0.000008$ at each endpoint, using positivity at a zero of $A$. There
$$
 F''=p(1-p)\big((1-2p)A-2A'-Qb\big)\ge-2.4375.
$$
Here $p\le1/2$ and the slopes are at most 3.25. The possible excess above the chord is bounded by $2.4375/(8\cdot200^2)<0.000008$. Where $A$ is negative, positivity alone suffices.

The [rational grid](../gates/grid.py) and [error estimates](../gates/weights.md#integer-details) give $p$ rounded up and $t$ rounded down within two units of $10^{-8}$. Each parent slope uses the adverse endpoint of the interval for $t$. The checker evaluates all parent lines at scale $8\cdot10^8$, and rounds $pw$ up at scale $10^8$ before adding 800 units. Intercepts have magnitude at most two. Child bounds have magnitude at most $10+3.25(3.47)$, so even the product in the rounded multiplication stays below $2.2\cdot10^{17}$. The remaining scaled comparisons fit signed 64-bit integers.

## Replay

Use `bash consistency/reversals/jumps/replay.sh` with GNU C++17, OpenMP, Python 3.11 or later, Bash and GNU core utilities. The script runs both integer tests, including the tighter pass for $J$ and the two restricted events. See the [recorded output](verified.log). A different floating-point proposal must still pass all exact comparisons.

## Independent verification

A [second derivation and checker](audit/README.md) certifies all three frequencies by a separate verification of the walk and a different grid in the parent occupation variable. On the four-child sources alone the conditional star calculation strengthens the bound to $V\le-1594073/9$. This gives expected positive variation above $93769/405$ on $J$ at zero score.

## Sharp rises with continuation

The [full local geometry and conditional counts](../turns/geometry/README.md) give the minimum rise separately on each turning symbol. The same computation bounds the source potential by $-184293.023$ on all of $L$ with arbitrarily long past and future. In a stationary equality law the expected positive variation on $J$ therefore exceeds 240.9059.

A [further restriction](../turns/README.md) requires the path to take a shared square exit immediately after the jump on consecutive turns. A memory-ten calculation gives frequency above $1/6147$ on this smaller event and [outside both near-minimum cores](../turns/outside.md).

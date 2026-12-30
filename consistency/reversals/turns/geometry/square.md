# A sharper minimum when the turning path uses a square

At unit activity take a [turning jump](../../jumps/README.md) $J_T$ from a four-child source $v$ through $i$ to a second step $b$. Require that $b$ is also adjacent to another present child of $v$. Thus the sampled path uses one side of an intact square. The other two-step route exists, though the ordered deletions may differ. Call this two-step event $E$. The step into $v$ and both displayed steps are turns.

**Theorem.** In physical limits with arbitrarily long past and continuation along this path, the minimum of $V(i)-V(v)$ on $E$ is
$$
M_\square=\frac{22110786+14863810s_*}{120+80s_*},
\qquad s_*=\frac{\sqrt{1025}-31}{16}.
$$
It lies in $(184319.11684210,184319.11684211)$. Every such path has $V(v)\le-M_\square$. Equality is physically sharp. At zero score the inequality for the source is strict almost surely on $E$.

Near this minimum the signed response has an exact split. At every source of such a path with $V(v)>-184320$, more than 86.8% and less than 86.9% goes through the jump. The rest begins a different path of the same length to the same exterior component. This last assertion uses the [signed action kernel](../../../joint/flow.md). We do not assume every stationary optimizer has signed marks.

## Why the first sharp example fails

Use the source coordinates and [notation of the four minima](README.md), taking $v=0$. In the [earlier near-minimum](sharp.md) the shared corner $b=Z-Y$ is a leaf after stepping to $y=-Y$. The alternative start through $Z$ has four children. Neither supplies a continued occurrence of $E$.

Here is the full reduction. Suppose $V(v)>-184320$. The [count table](README.md#conditional-counts-and-the-cost-of-continuing) at 184374 shows that the incoming symbol must be 3, the missing exit is $Y$, and the only potentially positive free shell is
$$
A=\{Z-X,Z-Y,2Z,Y+Z\}.
$$
Use excess $N(U)+184320D(U)$, where $N$ is the sum of the ordinary potential polynomial over configurations and $D$ is the configuration count. Neither is a response derivative. The excess is 7614 for $A$. Its negative is the loss on other masks. Put $z=-2Y$ and $t=Z-2Y$.

Use the [two maps on exterior configurations](README.md#two-maps-on-exterior-configurations). The [integer comparisons](square.py) give the following costs.

* Any extra shell site besides $z$ costs at least $421176/31>7614$ per preimage when vacating its blockers.
* Any third-shell neighbor of $A$ besides $t$ costs at least $157263/16>7614$ per preimage on setting that neighbor occupied.
* If both $z$ and $t$ are present, the first image costs at least $59071/31>226$ and the second costs $118210/16>7388$ per preimage. The images are disjoint since the first has free set containing $A$, whereas the second removes $b$. Together they cover $226+7388=7614$.

Consequently the physical shell is $A$ or $A\cup\{z\}$, and only $t$ can touch $A$ from outside. The only square has sides starting at $y$ and $Z$. The latter destination has four children. Taking $y$ deletes $Z$ since the source order of present exits is $0,3,2,4$. Continuation through $b$ forces $t$, excluding $z$. This leaves exactly $A$, the single contact $b,t$, and an arbitrarily long continuation through $t$.

## The two branches

Let $s$ be the occupation odds at $t$ after removing $b$, equivalently conditional on $b$ vacant. At $t$ the other potential neighbor $z$ is absent. Hence the [sharp continuation bound](README.md#sharp-odds-for-the-remaining-connection) with at most four remaining neighbors gives $s\ge s_*$. The occupied $t$ branch blocks only $b$ in the core. Counting separately with $t$ vacant and occupied gives
$$
-V(v)=\frac{22110786+14863810s}{120+80s}.
$$
This is increasing in $s$, and $V(v)>-184320$ forces $s<7614/118210$. The destination $y$ has only one child, so $V(y)=0$. Outside the reduction use $V(v)\le-184320$ and $V(i)\ge0$.

The two surviving routes have symbols $231$ and $330$. They are $0,y,b,t$ and $0,Z,b,t$. Both enter the component at $t$ with the same conditional law. The orders at $t$ can differ. With $p$ the source occupation and subscripts denoting ordered path probabilities of occupation at the corresponding vertex, direct counts give

$$
\begin{aligned}
p&=\frac{2+s}{15+10s},&
p_2&=\frac{1+s}{3+2s},&
p_3&=\frac{1+s}{13+9s},\\
p_{2b}&=\frac1{2+s},&
p_{3b}&=\frac1{3+2s},&
p_0&=p_4=\frac12 .
\end{aligned}
$$

For instance, after vacating the center and $X$, the two choices of $Z$ have weights proportional to $2(1+s)$ when occupied and $8(3+2s)$ when vacant. Factors from detached sites cancel. The strict-ancestor path products satisfy
$$
p(p_2p_{2b}+p_3p_{3b})=\frac{1+s}{(3+2s)(13+9s)}\le\frac1{39}.
$$

For a signed state, retain this core and $t$. All configurations with fixed value of $t$ have identical individual probability masses and identical individual signed masses by the local flips on the remaining vertices. Thus in the marginal perturbation $P+\epsilon D_{\rm signed}$ only $s$ and the common normalizing factor can vary. The root log odds have derivative one. Since the odds are $(2+s)/(13+9s)$, we have $\dot s=-(2+s)(13+9s)/5$. Differentiating the logs of the four ordered vacancy probabilities gives
$$
a_2=\frac{13+9s}{15+10s},\qquad
a_3=\frac{2+s}{15+10s},\qquad a_0=a_4=0.
$$
The first fraction increases with $s$. Its range is inside $(0.868,0.869)$. On the critical descendant tree no positive branch leads to a finite component, by iterating the normalized action law. The two masses therefore take the indicated routes all the way to $t$.

## Sharpness and exclusion of equality under stationarity

Take the [turn-2 approach](README.md#attaining-the-four-limits) with shell $A$. Use the spine $Z-kY$ for $k\ge2$. At even $k$ add four leaves in directions $\pm X,\pm Z$, omitting the $-Z$ leaf at $k=2$. All leaves are isolated from the remaining vertices except their attachment site. In particular $z$ is absent. The truncated graphs have arbitrarily long continuations on both routes. The same two-level recurrence as for the earlier construction gives $s\to s_*$. The [finite replay](square.log) checks both ordered histories, probabilities, agreement of their terminal components, and staggered derivative products for truncations through $k=33$. At $k=3$ the finite split **conditional on reaching the component** is $217/250$ to $33/250$. Finite derivatives have a source term.

The following argument also excludes equality in the [four previous minima](README.md) under a stationary zero-score law. In a remaining component with an infinite path from its root, choose the first edge of that path first in the vacancy product. The lower continuation bound is attained only when all available degree slots are used, the infinite child attains its upper bound, and each other factor equals $1/2$. Those other neighbors must be leaves. Otherwise after deleting the root and previous neighbors a second neighbor survives, because all siblings have the same parity. The vacancy factor would then be at least $33/65$, uniformly. For equality at the upper bound the infinite child must attain its lower bound and there can be no other neighbors, since any extra factor is at most $32/33$. These arguments hold on limits by the uniform bounds, including for the initial four-slot lower bound. The alternate order is used only to evaluate the same conditional probabilities. They are determined on each finite ball by ordinary vacancy conditioning.

Iterating, the limiting component is a single infinite path with finite leaves at alternating levels. In the cases in the previous table, equality requires the same extremal odds because the displayed fractional linear functions are strictly increasing. There is only one entrance to the exterior, and an infinite sampled path must reach it. From there onward exactly one child has infinite continuation at each step. A choice leading to a finite component cannot have positive stationary probability, since the process continues forever.

To see the score implication precisely, use the stationary mean kernel given the whole state. Its score is still zero by concavity and the [stationary pressure bound](../../../physical/stationary.md#exact-growth-rate). Consider the measurable set of states from which this kernel acts deterministically at every future step with probability one. It is forward invariant, so stationarity implies that there is almost surely no inflow from the complement. If it has positive mass the conditional stationary law on it has score at most $-\log 2$ because $p\le1/2$. Any complementary stationary law has score at most zero. This contradicts zero total score. Hitting that set in finitely many steps also has zero probability by stationarity. The argument excludes exact attainment and supplies no uniform improvement of $M_\square$.

Run `python3 -B verify.py` and `python3 -B square.py` in this directory with Python 3.11 or later.

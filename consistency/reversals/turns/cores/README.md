# Simultaneous rewards for the three exempt families

At unit activity fix the [ordered walk](../../../../mixing/README.md#which-branches-are-impossible) and any [physical stationary law](../../../physical/stationary.md) carrying [ordinary occupations](../../../joint/README.md#carrying-the-common-exterior). Resample the conditional action given the full state at each step. Write $\sigma$ for the original score, the mean of $\log p+H(a)$ with $p$ the current occupation and $H$ Shannon entropy.

At a four-child source with nonzero incoming symbol, call the union of the children’s other neighbor sets the visible shell. Use the [ordinary potential](../../../feasibility/ordinary.md) $V$. Let

* $S$ consist of these sources with $V>-184320$. Below we recover its two cases $S_z,S_t$.
* $T$ consist of these sources whose shell has exactly one site, shared by two children.
* $E_*$ be the [marked event](../README.md) at these sources with $V\le-184320$ and at least two visible sites. The first step must turn by symbol $j$ to a child with at most three exits. At three exits it must lack exit 0 for $j=1$ and exit 3 for $j=3$. The second step must reach a site shared with another child of the source.

**Theorem.** With $Q=9994/10000$,
$$
\sigma-\Pr(E_*)\log 40
+\Pr(S_z)\log 3+\Pr(S_t)\log 5+\Pr(T)\log(23/20)\le\log Q.
$$
In particular $\Pr(E_*)>1/6147$ at score zero. This keeps the [two individual rewards](../outside.md) while improving the [single-corner reward](../single.md). The key is that neither route through a single corner can reach $S$ at the corner. A second $T$ there requires small exterior odds.

We use the following inputs from the [height certificate](../README.md#the-marked-path-inequality). At message $u=-\log(1-p)$, heights $U$ are uniformly positive and at most $\min(0.65,0.4+7u/8)$. The one-step inequality bounds the sum of successor heights times $p/Q$ and the indicated mark factors by the current height. A factor $1/40$ is charged on the second step of a marked pair. The first step after a reset to flag zero cannot charge one. For every flag we use two further bounds from the [final sweep](../check.cpp).

| Legal row | Message range | Lower bound on $U$ |
|---|---|---|
| Incoming 3 with exits including $0,2,3,4$ | $[0.13,0.15]$ | $0.1$ |
| Nonzero incoming symbol with at least four exits | $[0.060,0.096]$ | $0.85u-0.024$ |

## A shell test using only the grandparent deletion

Take the source at $0$, with possible exits $X,Y,-Y,Z,-Z$ in symbol order. Write $y=-Y$, $b=Z-Y$, $z=-2Y$, $t=Z-2Y$ and
$$
A=\{Z-X,2Z,Y+Z,b\}.
$$
Work first in a finite region. Fix the occupations exterior to the source, its children and its visible shell. Let $F$ consist of shell sites free of occupied exterior neighbors. Write $D$ for the number of compatible interior configurations and $N$ for the sum of the potential polynomial evaluated on their occupied child masks. Test the excess $N+184320D$. At activity one we sum the counts and excesses over exterior independent sets with unit weights.

Each free shell site is specified for counting purposes by the mask of children it touches. The shell sites all have the same parity. Hence only the multiplicities of these masks matter. For each possible missing exit, include every multiplicity from zero through the number of positions of that type in the full lattice. This allows all histories. With $X$ missing the four singleton types have capacity three and there are four pair types of capacity one. In each other case the singleton capacities are $2,2,3,3$ and there are five pair types. Thus there are
$$
4^4 2^4+4\cdot 3^2 4^2 2^5=22528
$$
profiles before choosing the incoming symbol.

The [independent count](check.py) branches on one free site at a time. Vacancy drops the site and occupation also forbids its neighboring children. At the end, count the occupied center once and, with it vacant, every subset of the still eligible children. For the four nonzero incoming symbols the sole nonnegative result has incoming symbol 3, missing $Y$, masks $8,8,8,12$, $D=120$ and excess $7614$. These masks require exactly $F=A$.

Here are the remaining tests on this geometry. On a turn the new $+Y$ was the old forward direction, so the grandparent $-X-Y$ is absent. This leaves $z$ as the only possible single contact on $y$. For each exterior assignment with $F=A$ use the following maps. Loss denotes minus the excess of an image.

* If a visible site outside $A$ is present, vacate all its occupied exterior neighbors. At least one was occupied, so the multiplicity is at most $2^5-1$. The new free set contains $A$ and the extra site. For an extra other than $z$ the minimum loss is $421176$. If the only extra is $z$ the loss is $59071$.
* For a present third-shell site $w$ touching $A$, occupy it and vacate its occupied exterior neighbors. It started vacant. The sites vacated have the parity of the shell, so the resulting free set is exactly $A\setminus N(w)$. The multiplicity is at most $2^k$ with $k=6-|N(w)\cap B|$, where $B$ is the **full** possible visible shell for these four children. Each position in $B$ is either inside the count or absent. Among the twelve choices of $w$ the minimum loss divided by $2^k$ away from $t$ is $157263/16$. At $t$ it is $118210/16$.

Both $421176/31$ and $157263/16$ exceed $7614$. If both $z,t$ occur and no other extra occurs, the two images are disjoint by whether $b$ remains free. Their combined cost $59071/31+118210/16$ also exceeds $7614$. In each excluded case these maps cover every positive excess, forcing $V\le-184320$.

The remaining shell is $A$ or $A\cup\{z\}$. The only possible exterior contact of $A$ is $t$. Without either $z$ or $t$ the component is finite. Thus on a continuing path there are just the two disjoint cases $S_z,S_t$ according to which entrance is present. Both have a non-leaf child $y$. These conclusions pass to physical limits because the strict potential inequality holds eventually in finite approximants and the required geometry is local. A stationary sampled path continues indefinitely almost surely.

## The two entrances

Use the odds $s$ at the entrance isolated from the rest of the core, retaining its exterior neighbors. After division by the exterior weight with the entrance vacant, the two entrance weights are $1,s$. This follows by separating the two spins at the sole contact, and holds in a limit by finite vacancy conditioning. The order of the present source children is $X,Z,y,-Z$. The only continuing routes up to first arrival are

| Case | Routes | $-V$ | Source $p$ |
|---|---|---|---|
| $S_z$ | $0,y,z$ and $0,Z,b,y,z$ | $(22110786+15549565s)/(120+84s)$ | $4(1+s)/(30+21s)$ |
| $S_t$ | $0,y,b,t$ and $0,Z,b,t$ | $(22110786+14863810s)/(120+80s)$ | $(2+s)/(15+10s)$ |

For a route $\pi$ write $w_\pi$ for the product of occupation probabilities on its strict ancestors, in their successively deleted graphs. The sums are
$$
\begin{aligned}
S_z:\quad &\sum_\pi w_\pi=\frac{36(1+s)}{(30+21s)(26+17s)}\le\frac3{65},\\
S_t:\quad &\sum_\pi w_\pi=\frac{1+s}{(3+2s)(13+9s)}\le\frac1{39}.
\end{aligned}
$$
The inequalities follow by clearing denominators. The potential condition gives $s<7614/59071$ and $s<7614/118210$ respectively. On each interval the source $p$ is monotone. At both endpoints $p\ge0.13$ and $(1-p)(1+0.15+0.15^2/2)>1$, placing $u$ in the first height range.

With terminal flag zero and rewards $r=3,5$ respectively,
$$
\sum_{\pi}r Q^{-|\pi|}w_\pi U_\pi
\le Q^{-4}\,0.65\max(9/65,5/39)<0.1\le U.
$$
The only possible intermediate vertex with four children is $Z$, where three children are leaves. Every source in $S\cup T$ has at least two non-leaf children. No other reward is due before the entrance.

## A single visible corner

Write $i,k$ for the two arms in their order and $x=i+k$ for the sole visible site, identifying the arms with their positions. Let $R$ be the odds at $x$ after removing the center and all four children. At most four neighbors remain, so $1/16\le R\le1$. Given the exterior weights $1,R$ at $x$, the occupied and vacant center weights are $1+R$ and $4(4+R)$. Ordered deletion gives
$$
p=\frac{1+R}{17+5R},\quad
p_i=\frac2{4+R},\quad p_{ix}=\frac{R}{2+R},\quad
p_k=\frac1{2+R},\quad p_{kx}=\frac R{1+R}.
$$
For clarity, the checker counts the three small cores directly by enumerating independent sets. It tries every order at intermediate steps, and all source orders in this single-corner case. The formulas for $p$ and the route sums are checked at nine distinct entrance weights $0,\ldots,8$. Every individual probability is a quotient of affine polynomials, since each core contains the entrance once. The two products together use at most six factors and the displayed targets have degree at most two in numerator and denominator. Clearing denominators leaves degree at most eight, so nine evaluations prove the identities.

Stop one edge beyond $x$. Each of the two arms has just one exit. On the early path the unused arm $k$ remains a leaf at $x$. On the late path $i$ has already been deleted. In both cases the position of the other arm relative to $x$ is **the new $-Y$**, since the new $+Y$ was the preceding forward direction. That position is therefore a leaf or absent. It cannot be the non-leaf $y$ required by $S$.

If $x$ itself is in $T$, its own source formula implies odds at most $1/10$. Its odds upon arrival are $R/2$ or $R$, so **overlap requires $R\le1/5$**. A block begun in $T$ therefore has no $S$ reward and at most one additional $T$ reward.

The source satisfies $17/277\le p\le1/11$, so $0.060\le u\le\log(11/10)<0.096$. Put
$$
H=0.85(p+p^2/2)-0.024\le U,\qquad
L=p(p_i p_{ix}+p_k p_{kx})=\frac{3R}{(17+5R)(4+R)}.
$$
The only continuing steps at $x$ go to exterior neighbors. On either route their messages sum to $-\log R$ by the ordered vacancy product. On the early route the retained leaf contributes the separate factor $1/2$. Consequently the sum of terminal heights on each route is at most
$$
B=\min(13/5,\ 8/5-(7/8)\log R).
$$
This bound permits different exterior orders and walk labels on the two paths.

With $c=23/20$, we claim
$$
c L B<Q^3 H\quad (0<R\le1),\qquad
c^2 L B<Q^3 H\quad (0<R\le1/5).
$$
For the first inequality put $a=(1-R)/(1+R)$. The series for $2\operatorname{atanh}(a)$ gives $-\log R\le 2a+2a^3/[3(1-a^2)]$. For the second use $B\le13/5$. Set $n=1+R$, $P=17+5R$, $D=4+R$. The two upper bounds for $RnB$ are respectively
$$
K_1=\frac85 Rn+\frac7{48}(1-R)(1+10R+R^2),
\qquad K_2=\frac{13}5 Rn .
$$
For $j=1,2$ test the quartic
$$
F_j(R)= Q^3 D n\left[\frac{17}{40}n(2P+n)-\frac3{125}P^2\right]-3c^j P K_j .
$$
This is the cleared difference using the indicated bound. The table gives the coefficients in ascending powers of $w$ of $(1+w)^4F_j((l+hw)/(1+w))$, rounded down by exact arithmetic.

| $j$ | $[l,h]$ | Coefficients rounded down |
|---|---|---|
| 1 | $[0,1/2]$ | $23,56,39,6,1$ |
| 1 | $[1/2,1]$ | $1,1,25,55,31$ |
| 2 | $[0,1/5]$ | $31,112,140,72,11$ |

All coefficients are positive, proving the comparisons on each interval including its upper endpoint. Thus the weighted sum of terminal heights divided by $Q^3$ is bounded by $U$, with all rewards inside the block included.

## Stopping and stationarity

Use the mean action $m_i(x)=\mathbb E[a_i\mid x]$ of the full state as a Markov transition rule. This leaves the state marginal stationary, and its score is at least $\sigma$ by entropy concavity. Leaves have zero marginal probability. At every finite time the path therefore continues almost surely. Conditional on almost every starting state, every finite prefix of positive probability has continuing extensions. This suffices to drop all paths that terminate inside a core.

Fix a length $N$ and such a starting state. Choose walk labels on its entire finite prefix from a single physical approximant matching the discrete geometry. Only the labels are borrowed. The probabilities, states and decisions to enter blocks are those of the limiting tree. Scan forward while at least four steps remain.

* At $S$ or $T$ use the corresponding block with terminal flag zero. The stopping routes are disjoint as path cylinders, even when they enter the same component. The terminal is processed next.
* Otherwise use one marked step. Any factor $1/40$ charged here comes from a preceding ordinary step, because the initial and reset flags are zero. Its originating source was outside $S\cup T$. The marked pair has a shared site, so its shell cannot be empty. A singleton would be in $T$. It follows that every such charge belongs to $E_*$. Adding charges for any missed $E_*$ can only decrease weights.

These comparisons apply at every reached prefix separately. At a $T$ block the two routes may incur different rewards, each bounded by the appropriate power of $c$ above. Fewer than four unprocessed steps cost a fixed factor since the number of choices, rewards and inverse heights are bounded. Iteration over the prefix tree yields
$$
\sum_{\text{supported paths}}
\left(\prod_{j=0}^{N-1}p(x_j)\right)
40^{-\# E_*}3^{\#S_z}5^{\#S_t}c^{\#T}\le C Q^N.
$$
Counts use the $N-1$ consecutive pairs and the $N$ strict ancestors. The constant is uniform, so no measurable selection of auxiliary labels is needed.

Apply log-sum to the path probabilities conditional on the starting state, then integrate. The entropy of the step word conditional on that state averages to $N\mathbb E H(m)$ by the chain rule and deterministic rerooting given the step. Stationarity gives expected counts $(N-1)\Pr(E_*)$ and $N$ times each source probability. Divide by $N$ and pass to the limit. This gives the theorem, and $40\cdot9994^{6147}<10000^{6147}$ gives the strict frequency.

From the repository root run

~~~sh
python3 -IB consistency/reversals/turns/cores/check.py
~~~

The [checker](check.py) uses Python 3.11 or later and only the [coefficient table](../../../feasibility/drift.txt) as project input. It verifies the finite shell counts, image costs, small-core identities and scalar comparisons. The walk heights are a separate input to the proof. The conclusion concerns actual stationary lifts with the stated transition convention. It supplies no existence or nonexistence result for a zero-score law.

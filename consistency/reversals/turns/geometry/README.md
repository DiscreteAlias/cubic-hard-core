# The sharp rise on each of the four turns

At unit activity use the [ordered walk](../../../../mixing/README.md#which-branches-are-impossible) and the [ordinary potential](../../../feasibility/ordinary.md). At the source let $l$ be the incoming symbol and $h$ the unique missing exit. We require $l\ne0$, so this is a four-child row in $L$. A [turning jump](../../jumps/README.md) $J_T$ goes by a nonzero step $j$ to a row with at most three children. At degree three the child must lack exit 0 if $j=1$ and exit 3 if $j=3$. These exit numbers use the **destination** frame.

Consider limits of physical paths with arbitrarily many steps both before and after the chosen edge. The following are the **minimum** rises $V(x_j)-V(x)$ in that class. Set

$$
r=\frac{\sqrt{1025}-31}{32},\qquad M_j=\frac{a+b r}{c+d r}.
$$

| $j$ | Last three directions in the source frame | $a$ | $b$ | $c$ | $d$ | $M_j$ rounded down |
|---:|---|---:|---:|---:|---:|---:|
| 1 | $Y,X,Y$ | 3147983 | 1887127 | 17 | 9 | 185580.41823 |
| 2 | $Y,X,-Y$ | 22110786 | 31099130 | 120 | 168 | 184293.02300 |
| 3 | $Y,X,Z$ | 8487518 | 5299372 | 44 | 26 | 193099.23504 |
| 4 | $Y,X,-Z$ | 22110786 | 12978340 | 120 | 68 | 184373.17819 |

The smallest rise occurs on a return around a square. We also prove **$V(x)\le-M_2$ at every such $L$ source**, with no condition on its next step. With no future requirement the sharp bound is instead $V(x)\le-3685131/20=-184256.55$.

In particular, on any [stationary lift](../../../joint/README.md#carrying-the-common-exterior) with score zero, the positive variation of $V$ restricted to **all** direct jumps $J$ exceeds **240.9059 per step** in expectation. Indeed each $J$ destination has $V\ge0$ and $\Pr(J)>1/765$ by the [jump theorem](../../jumps/README.md). Stationarity gives the same lower bound on total negative variation. One may sample the current edge after any fixed past length and continue for any fixed number of steps. The finite discrete geometry and the local moments pass to [physical limits](../../../physical/stationary.md#which-states-are-allowed). The examples establishing sharpness are physical paths. We make no claim that they occur in a stationary equality law.

## Exactly which turns are possible?

Write $(e_0,\ldots,e_4)=(X,Y,-Y,Z,-Z)$. A visible shell site has ambient distance two from zero and is adjacent to a present $e_i$. There are 17 candidate sites before the hole and history are applied. Put $R_i=-X+e_i$ for $1\le i\le4$. Visibility still requires $i\ne h$ for $R_i$.

Every visible subset is possible subject to the following rules.

| Source | Allowed among the four $R_i$ | Further restriction |
|---|---|---|
| $l=1$ | None | |
| $l=2$, $h\ne2$ | $R_4$ | |
| $l=h=2$ | $R_1,R_3,R_4$ | $R_1$ and $X-Y$ cannot both be present |
| $l=3$ or $4$ | $R_3,R_4$ | |

Choose $j\notin\{0,h\}$. In the destination frame exit 2 is $R_j$ because its new $+Y$ points along the old $+X$. Every other destination exit can be chosen freely. For $J_T$ apply the degree and exception rules above and require a nonempty destination. For example the square return always lacks exit 2. On the planar forward turn this exit is possible only for $l=h=2$. The extra incompatibility in the table never concerns two exits of the same turning destination.

The counts of projected pairs $(h,\text{destination exit set})$ are as follows.

| $l$ | $j=1$ | $j=2$ | $j=3$ | $j=4$ |
|---:|---:|---:|---:|---:|
| 1 | 44 | 56 | 44 | 56 |
| 2 | 52 | 56 | 52 | 100 |
| 3 | 44 | 56 | 76 | 100 |
| 4 | 44 | 56 | 76 | 100 |

There are 1,012 projected pairs. Retaining the whole visible shell gives 204,800 labelled source masks, and 484,096 choices of a mask and an admissible turning jump with nonempty destination.

### Checking the history and the extensions

The [checker](verify.py) runs backwards over all words of five incoming symbols ending with $l$. Given the old and new symbols $i,j$, invert the frame update at each step. Delete the previous position, its back neighbor and its earlier exits. Discard any history deleting a later path vertex or a required exit. Earlier histories can only remove more sites. Keeping inclusion-maximal remaining visible sets gives the 21 masks in the table, one per $(l,h)$ except two for $(2,2)$.

For each maximal mask the checker also finds a word starting with 0 that works after an arbitrarily long straight approach. Earlier steps on that approach have symbol 0 and go first. After stepping to any present $e$ and then to any retained adjacent shell point $p$, use the ray $p+t e$, $t\ge1$. All these rays can be added at once. They increase ambient distance at every step, so subsequent earlier-sibling deletions cannot remove a later path vertex. These rays add no shell sites.

It suffices to check ten sites of each ray against the earlier deletions and the straight approach. The initial four steps have positions of norm at most four, and their deletions have norm at most five. A ray starts at norm two. Two coordinate rays from points of norms at most four and two can intersect only with a witness within seven steps of both starts. For distinct axes this follows coordinate by coordinate. For parallel axes take the first common vertex. Thus truncating the incoming and outgoing rays gives witnesses for all lengths. Removing any unwanted visible sites preserves the corresponding surviving paths.

## Conditional counts and the cost of continuing

Let $U$ be the set of visible shell sites unblocked by a fixed independent set outside the center, present exits and visible shell. For the potential polynomial evaluated at an occupied exit mask $s$ write $v(s)$. With the center vacant the number of choices at that mask is

$$
2^{|U\setminus \Gamma(s)|},
$$

where $\Gamma(s)$ is the union of its neighbors. The occupied center contributes another $2^{|U|}$ choices at value $v(0)$. Write $D(U)$ for the resulting count and $N(U)$ for the sum of the polynomial values. Sum both over exterior configurations before dividing to get the physical potential. Blocked sets are deletions, so $U$ obeys the source geometry table.

Use the sets
$$
A=\{Z-X,Z-Y,2Z,Y+Z\},\quad z=-2Y,\qquad
P=\{Z-X,2Z,Y+Z\}.
$$

For a test value $q$ define the excess $E(U)=N(U)+qD(U)$. The integer count checks give exactly the following positive exceptions. Every other allowed $U$ in each row has strictly negative excess.

| Test | $q$ | $(l,h)$ | Positive $U$ | $E(U)$ |
|---|---:|---|---|---:|
| All $L$ | 184294 | $(3,1)$ | $A$ | 4494 |
| All $L$ | 184374 | $(3,1)$ | $A$ | 14094 |
| $h\ne1$ | 185581 | $(2,3)$ | $\varnothing$ | 6894 |
| $h\ne3$, at most two sites of $U$ touching $Z$ | 193100 | $(3,1)$ | any two-element subset of $P$ | 8882 |

Here $N(A)=-22110786$ and $D(A)=120$, giving the bound without a future requirement. The last row will be used only if the **physical** exit $Z$ has at most two children. Thus at most one of the three positive pairs can occur in any fixed physical graph in that case. The destination potential on $J_T$ is zero except when $j=3$ has three children, when it equals 17868. In that case the rise already exceeds $193100$.

### Two maps on exterior configurations

Fix the physical graph. Let $C$ denote the unique possible positive free set in the applicable row. Only exterior configurations with $U=C$ need compensation. An extra is a *present* visible shell site outside $C$.

* For an extra $x$, vacate all its occupied exterior neighbors. The image has $U'\supseteq C\cup\{x\}$. If $x$ has at most $b$ exterior neighbors, there are at most $2^b-1$ preimages because $x$ was blocked. Always $b\le5$. If $x$ touches two present exits then $b\le4$.
* For a present third-shell site $t$ touching $C$, occupy $t$ and vacate all its occupied exterior neighbors. The image has $U'=C\setminus \Gamma(t)$. Removing those exterior neighbors cannot unblock a shell site by parity. There are at most $2^b$ preimages for $b$ exterior neighbors of $t$. In particular $b\le5$. Every potential visible neighbor of $t$ is retained inside the count or absent, so all of them can be subtracted from six to upper bound $b$.

The maps send exterior independent sets to exterior independent sets. All have unit weight before the interior count. Images of a map of the first kind and one of the second kind are disjoint. Images for two distinct $t$ are disjoint too, since all third-shell neighbors of $C$ are initially vacant. When using two maps of the first kind we explicitly bound their overlap.

### Reduction to a single connection

The following integer tests use the [same checker](verify.py). Each compensation is measured in units of $-E(U')$ at the image, allowing for the stated multiplicities.

**All $L$, including turn 2.** Use $q=184294$. For any extra other than $z$, the first map gives $E(U')+31E(A)\le-286282$. For any $t$ touching $A$, the second gives $E(U')+2^b E(A)\le-48386$ across all twelve choices. Either test gives $V\le-184294$. The remaining physical shell is $A$ or $A\cup\{z\}$ with no third-shell neighbor of $A$. With the first shell choice the root component is finite. In the second, all continuation to infinity goes through $z$. It has at most **four** exterior neighbors because $z+Z$ would touch $Z-Y$.

**Turns 1 and 4.** Use the respective positive cases $C=\varnothing,A$ at $q=185581,184374$. A nonempty destination requires a physical extra $x$ touching $e_j$. If $x$ touches two exits, the first map alone gives $-E(U')\ge15E(C)$. Otherwise use these splits.

| Turn | Share for $x$ | Share for another extra or a third-shell neighbor of $C$ |
|---:|---:|---:|
| 1 | 6752 | 142 |
| 4 | 13000 | 1094 |

The $x$ image covers 31 times its share. Another extra's image covers 31 times the other share. Every image containing both extras covers 31 times the **sum**, enough for both sets of preimages. A third-shell neighbor of $C$ gives 32 times the other share by the second map. Thus it remains only to treat $C\cup\{x\}$ with no third-shell neighbor of $C$, where $x$ touches one present exit, has at most five exterior neighbors and carries every long continuation.

**Turn 3 with at most two children.** Use $q=193100$ and a pair $C\subset P$. The destination has no other children. Each member of $C$ touches only $Z$ among the present exits. Continuation through $Z$ therefore needs a third-shell neighbor $t$ of $C$. The second map covers $32\cdot8700$, and covers $32\cdot8882$ if $t$ touches both members. Another such neighbor gives a disjoint second image. Any extra covers $31\cdot182$ by the first map. Since $8700+182=8882$, only a sole $t$ touching one member of $C$, with no extras, remains. All long continuations go through $t$, which has at most five exterior neighbors.

## Sharp odds for the remaining connection

In an induced rooted component having a simple path of length $n$ from the root and at most five root neighbors, let $L_n,U_n$ bound the root occupation odds from below and above. Take
$$
L_0=1/32,\quad U_0=1,\qquad
L_n=\frac{1}{16(1+U_{n-1})},\qquad U_n=\frac{1}{1+L_{n-1}}.
$$
In the odds product take the first path edge first. Its child retains a path of length $n-1$ and has at most five neighbors. Each other factor is between $1/2$ and one. The lower bounds increase and the upper bounds decrease. The limiting lower bound is the positive solution of $16r^2+31r=1$. If the initial degree is at most four, the lower bound at that step doubles.

In each remaining case remove the interior except for the single connecting site. Let $s$ be its odds in the resulting graph. Arbitrarily long continuations give $s\ge r$ in the limit, and $s\ge2r$ for $z$ in the all-$L$ case. For a connecting shell site $x$, the numerator and denominator are the two entries of
$$
(N,D)(C)+s\big[(N,D)(C\cup\{x\})-(N,D)(C)\big].
$$
Here we divide both totals by the exterior count with $x$ vacant. The two terms separate $x$ vacant from $x$ occupied. For turn 3 the connecting site is instead $t$ outside the observed shell. Its occupied term is $s(N,D)(C\setminus \Gamma(t))$. The counts below use the **negative** numerator.

| Turn | $(-N,D)(C)$ | $(-N,D)$ on adding the shell site, or on removing the blocked site for turn 3 |
|---:|---|---|
| 1 | $(3147983,17)$ | $(5035110,26)$ |
| 2 | $(22110786,120)$ | $(37660351,204)$ |
| 3 | $(8487518,44)$ | $(5299372,26)$ |
| 4 | $(22110786,120)$ | $(35089126,188)$ |

Each resulting magnitude is increasing in $s$ by cross multiplication. Substitution gives the four $M_j$ in the opening table. All are smaller than their respective integer cutoffs, completing the bounds.

## Attaining the four limits

Take induced graphs with these specified source stars, shells and incoming paths. Begin with a long straight approach and truncate the outgoing ray at lengths tending to infinity.

* For turn 1 take $(l,h)=(2,3)$. Approach through $-X-kY$ in decreasing $k$ to $-X$, then step to zero. Use shell $\{2Y\}$.
* For turns 2, 3 and 4 take $(l,h)=(3,1)$. Approach through $-X-Y+kZ$ in decreasing $k$ to $-X-Y$, then take $+Y,+X$. The last two symbols are 4 and 3. The respective shells are $A\cup\{-2Y\}$, $\{2Z,Y+Z\}$ and $A\cup\{-2Z\}$.

Continue along $k e_j$. At depths $2,4,6,\ldots$ add all four perpendicular leaves, except that for turn 2 at depth 2 omit the $+Z$ leaf. For turn 3 use instead depths $3,5,7,\ldots$. These leaves have no other neighbors in the remaining graph. The decorated path realizes the alternating lower and upper odds recursions, including the factor two at the start for turn 2. Indeed a decorated vertex with four leaves has odds $1/[16(1+R_{\rm next})]$, and a bare vertex has odds $1/(1+R_{\rm next})$. Their two-step composition contracts on $[0,1]$ by differentiation.

The checker follows the moving frames and earlier deletions, tests all induced adjacencies at the attachments and confirms the forward paths through length 16. Beyond this range the same two levels repeat farther from the finite core. The incoming rays are disjoint from the added sites and their straight steps have no earlier exits. The resulting destinations have respectively one, two, two and one children, all with zero potential. To attain the bound without a future requirement take the turn-2 approach with shell $A$ alone and no attachments, then take exit 2.

Run `python3 -B verify.py` here with Python 3.11 or later. The only input is the [coefficient table](../../../feasibility/drift.txt), whose digest is checked. See the [recorded output](verified.log).

## Shared signed response

In the remaining case with $V>-184294$, [the exact signed branching rule](sharp.md) is determined by one conditional odds ratio. It sends more than 96.2% of the action through symbol 2. The rest goes through symbol 3 and enters the same component two steps later.

When the second step uses the opposite corner of an intact square and the path continues, the [sharp rise](square.md) increases to $184319.11684210\ldots$. Exact attainment of any of the four minima above has zero probability under stationary equality.

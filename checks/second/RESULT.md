# Two second-shell sites and nine third-shell sites

Lunars Research · Computer-assisted result · 27 December 2026

## Finite statement

At activity one on the cubic lattice, use the [unchanged exterior](candidate/weights.txt) on the radius-five ball. Let $L_i$ be shell $i$ of the origin in graph distance. Choose two sites of $L_2$ and nine sites of $L_3$. For a query among them, fix the other ten spins and allow vacant, occupied or free root. Alternatively, query the root while fixing all eleven spins. For each legal comparison, with $P$ the probability mixture and $D$ its signed counterpart, the [calculation](METHOD.md) establishes
$$
0\le R=(-1)^{\lVert q\rVert_1}
\left(\frac{D(E,q=1)}{P(E,q=1)}-\frac{D(E,q=0)}{P(E,q=0)}\right)<1.
$$
Only branches of positive mass are compared. A class is an orbit under all 48 signed coordinate permutations. A support lists the sites before choosing spins and the query. An unforced comparison has no fixed nonroot vacancy forced by an occupation common to both branches. A new comparison is outside all earlier credits, including numerical lists, forced vacancies and graph separations.

## All nine shapes

In each pair the first site is $(-2,0,0)$ when an axial site occurs and $(-1,-1,0)$ otherwise. The table gives the second site and truncated maxima. Each row links to exact rational enclosures with the maximizing classes and orbit sizes.

| Geometry | Second site | Support orbits | Full maximum | Unforced | New |
|---|---|---:|---:|---:|---:|
| [Axial, opposite](proof/peaks4.log) | (2,0,0) | 10,219,200 | 0.9805615980607856 | 0.9737253628657733 | 0.9719340510544565 |
| [Axial, perpendicular](proof/peaks5.log) | (0,-2,0) | 40,794,568 | 0.9947673911085087 | 0.9717146156362480 | 0.9714014963254724 |
| [Axial and diagonal, same side](proof/peaks6.log) | (-1,-1,0) | 81,577,716 | 0.9871243210520452 | 0.9733360533071800 | 0.9733360533071800 |
| [Axial and diagonal, opposite side](proof/peaks7.log) | (1,-1,0) | 81,577,716 | 0.9796803507256986 | 0.9746913130370313 | 0.9715513287969655 |
| [Axial and diagonal, off plane](proof/peaks8.log) | (0,-1,-1) | 81,517,240 | 0.9814893284743212 | 0.9753941841405954 | 0.9753941841405954 |
| [Diagonal, opposite](proof/peaks9.log) | (1,1,0) | 20,400,904 | 0.9411163143812530 | 0.9411163143812530 | 0.9400093425862552 |
| [Diagonal, perpendicular](proof/peaks10.log) | (-1,1,0) | 40,826,336 | 0.9777288645552045 | 0.9760003570467387 | 0.9729749423715309 |
| [Diagonal, dot product −1](proof/peaks11.log) | (0,1,-1) | 81,505,820 | 0.9605343738546199 | 0.9603444050041801 | 0.9603444050041801 |
| [Diagonal, dot product +1](proof/peaks12.log) | (-1,0,-1) | 81,517,240 | 0.9817095345388180 | 0.9812948337119071 | 0.9812948337119071 |

The [joint comparison](proof/joint.log) uses rational ordering. Each displayed interval below has width at most $10^{-36}$.

- **Full** — 0.994767391108508750453403257703422683 to 0.994767391108508750453403257703422684, with 1 class and 24 labelled images. Axial, perpendicular.
- **Unforced** — 0.981294833711907169529459356844573170 to 0.981294833711907169529459356844573171, with 1 class and 48 labelled images. Diagonal, dot product +1.
- **New** — 0.981294833711907169529459356844573170 to 0.981294833711907169529459356844573171, with 1 class and 48 labelled images. Diagonal, dot product +1.

### Full winner

Query $(-2,-1,0)$, root free. Occupied pins are $(0,3,0), (3,0,0)$. Vacant pins are $(-3,0,0), (-1,-2,0), (-1,2,0), (0,2,0), (1,2,0), (2,0,-1), (2,0,0), (2,0,1)$. Both inner vacancies are forced by the occupied tips. Dropping both gives the same conditional response. The reflection reversing the third coordinate fixes the representative. The three full winners for the perpendicular diagonal pair are also equivalent after dropping their respective forced vacancies.

### Largest newly credited response

Query $(-1,-1,-1)$, root free. Occupied pins are $(0,0,3), (0,1,1), (0,3,0)$. Vacant pins are $(-3,0,0), (0,-3,0), (0,0,-3), (1,0,1), (1,0,2), (1,2,0), (2,0,1)$. The old-list and forced-vacancy filters are checked independently of the extremum calculation.

## A sharp restriction across all pairs of interior sites

Combine this result with the high lists for [two first-shell sites](../two/RESULT.md) and [one site on each interior shell](../pair/RESULT.md), all at the same exterior. There are **19,403,909,040,262** classes with exactly two interior sites. The [audit](proof/rays.log) gives the maximum 0.994767391108508750… on this entire sector. The largest unforced response is 0.990748961166422907…, on a first-shell pair.

Let $c$ be the exact response of the following mixed pair, with free root and query $(-1,-1,-1)$. Occupy just $(0,0,3)$. Fix the following vacancies
$$
(-3,0,0),\ (-1,0,2),\ (0,-3,0),\ (0,-1,2),\ (0,0,-3),\ (0,0,1),\ (0,0,2),\ (0,1,2),\ (1,0,2).
$$
Two integer transfers give
$$
0.988695979637994911727866548917943298 < c < 0.988695979637994911727866548917943299.
$$

**If $R>c$, the root is free, the query lies on $L_3$, and precisely two fixed sites are occupied.** They are $3u,3v$ for perpendicular signed coordinate unit vectors $u,v$. The two inner sites are vacant and are selected from $\{u,2u,v,2v\}$. This cutoff is sharp since the displayed one-tip exception attains it. The geometry is necessary. It does not imply a large score. The family itself comprises 87,727,620 classes.

| Locations of the two interior sites | Classes above $c$ | Classes above 0.99 | Labelled above 0.99 | Unforced classes above 0.99 |
|---|---:|---:|---:|---:|
| Both in the first shell | 2 | 2 | 96 | 2 |
| One on each shell | 210 | 122 | 5,040 | 0 |
| Both in the second shell | 55 | 33 | 1,368 | 0 |
| **All** | **267** | **157** | **6,504** | **2** |

Deleting forced vacancies reduces the 267 classes to 162, and the 157 above 0.99 to 96. A stricter condition requiring both occupied tips to have negative dot product with the query fails. Two mixed classes, equivalent after removing their forced pin, give 0.990115571933947739….

The earlier [all-outer and one-interior result](../one/RESULT.md) makes T1 the unique maximizing class on the **26,653,949,841,881** tenth-layer comparisons up to symmetry having at most two interior sites. The [same calculation](proof/rays.log) also recounts T1 and verifies its score between 0.999752245136690423280429 and 0.999752245136690423280430. The earlier dominance over the zero- and one-interior families is inherited.

## One or two outward replacements suffice above 0.97

In this section a source is an **unforced** comparison on this profile with $R>97/100$. All 482 source classes have a free root and a third-shell query. Keep the query, root status and every original outer spin. Release either fixed inner site and prescribe either spin on an unused outer site. The second inner site stays fixed. Only legal comparisons qualify. For a simultaneous change release both inner sites and prescribe spins on two distinct unused outer sites.

**Every source can be improved.** The [single-change test](proof/floor.log) and [two-vacancy test](proof/corner.log) give a sharp distinction.

| Single outward change | Classes | Labelled | Newly covered classes |
|---|---:|---:|---:|
| Some move strictly improves | 354 | 16,440 | 301 |
| Every legal move strictly loses | 128 | 6,144 | 121 |
| Total | 482 | 22,584 | 422 |

No best move ties its source. All 128 failures have the following geometry, up to permutation and reflection. For signed coordinate unit vectors $u,v,w$ on three distinct axes the occupied sites are precisely
$$
3u,\quad 3v,\quad u+v.
$$
The second inner site is vacant at $u+w$ after possibly swapping $u$ and $v$. In **every** failure release both inner pins and prescribe vacancies at
$$
2u+v,\qquad u+2v.
$$
Both sites were previously unspecified. They are neighbors of the occupied inner diagonal, so fixing either vacant in the original source would have been redundant. The simultaneous move removes that diagonal.

The same move works for **all 386 source classes whose entire fixed occupation set is $3u,3v,u+v$**, including 258 that also admit a single improvement. In this larger family the second interior vacancy need not be at $u+w$. The [minimum gain](proof/corner.log), attained within the 128 failures, lies strictly between 0.002643771665642952579917918229947073 and 0.002643771665642952579917918229947074. The minimum target score lies between 0.973189858490565475961159480784779143 and 0.973189858490565475961159480784779144. These statements concern this prescribed choice. Other pairs can do better. A wider [trial](proof/vacancies.log) gives an improvement of more than 0.00597 on each of the 128 failures when the two vacancies can be chosen among the unused tips and sites at distance two from an occupied tip.

The condition on the entire occupation set matters. With a fourth occupation there are 16 applicable choices, of which nine decrease the response. In the four source classes with five occupations, both applicable choices decrease it. All these cases have a successful single change. The 386 sources with the stated occupation set and the 386 sources that cannot cross 0.98 in one move are defined by different tests.

### How badly can a single move perform?

The [jump calculation](proof/jump.log) shows that 96 of the 482 classes admit a single change reaching strictly above 0.98. Only two sources are themselves above 0.98. The highest, which is new, improves. The other is the highest example for which the goal fails.

For each source $s$, let $M(s)$ be the maximum over legal single replacements. The following two minima have the same unique source class with 48 images, by [exact counts and exclusions](proof/floor.log).

- The least $M(s)$ is between 0.964273337821756678133277305829404698 and 0.964273337821756678133277305829404699.
- The least $M(s)-R(s)$ is between -0.005816440286345292205719984012325895 and -0.005816440286345292205719984012325894.

Query $(-2,-1,0)$, root free. Occupied pins are $(0,3,0), (1,1,0), (3,0,0)$. Vacant pins are $(-3,0,0), (-1,-2,0), (0,0,-3), (0,1,-2), (0,1,-1), (0,2,-1), (2,0,1)$. Its response is 0.970089778108101970…. The unique best move releases $(0,1,-1)$ and occupies $(0,-3,0)$.

### Strict obstruction at 0.980423344802741134…

The [strict example](proof/stuck.log) has query $(-2,-1,0)$ and free root. Occupy $(0,3,0),(1,1,0),(3,0,0)$. The fixed vacancies are
$$
(-3,0,0),\ (-1,-2,0),\ (0,2,-1),\ (1,0,-1),\ (2,-1,0),\ (2,0,-1),\ (2,0,1).
$$
Of 116 proposals, 112 are legal. The best releases the vacancy $(1,0,-1)$ and occupies $(0,-3,0)$, giving 0.979240411148694394622962879078591946…. All moves strictly lose. The source belongs to an earlier list.

Release both interior sites and consider all [1,624 assignments](proof/simultaneous.log). Every assignment is legal. Exactly 116 improve this source, all adding two vacancies. The unique maximum is 0.999672963431158840440666096012187891… for vacancies at $(0,2,1)$ and $(2,1,0)$. This is below T1. The prescribed pair above is one improving choice and differs from the optimal pair. With one or two extra occupations the respective maxima are 0.976794343562182712… and 0.925188151361844023….

A separate [near miss](proof/exchange.log) starts at 0.970034824241857436…. Two of its 112 legal single changes improve the source. The unique best gives 0.979999022975366416578717062893877210…. The exact shortfall from 0.98 is between 0.000000977024633583421282937106122789 and 0.000000977024633583421282937106122790.

## Coverage and scope

The [ledger](proof/reconcile.log) counts each class once. The movement tests add no further coverage.

| Entry | Classes | Labelled comparisons |
|---|---:|---:|
| Entire profile | 10,579,162,281,030 | 507,768,051,920,490 |
| Prior lists or forced vacancies | 6,674,980,491,181 | 320,379,120,692,694 |
| Further separated queries | 1,914,306,936 | 91,865,881,194 |
| **Added by these nine sweeps** | **3,902,267,482,913** | **187,297,065,346,602** |
| Total now covered | 120,335,577,523,757 | 5,775,408,138,050,704 |
| Still open | 23,567,745,828,448 | 1,131,102,770,550,028 |
| Entire tenth layer | 143,903,323,352,205 | 6,906,510,908,600,732 |

Coverage is 83.62251456% by classes. All remaining comparisons have at least three interior sites. The exterior has not been refitted. The [full calculation](METHOD.md) uses interval exclusion, integer confirmation of every candidate for the extrema, and prior credits as indicated. It is a finite computer-assisted result. The unrestricted tenth layer, the full shared-exterior program and strong spatial mixing at activity one remain open.

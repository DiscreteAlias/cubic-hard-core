# One missing site and the physical geometry at turn 1

Use the [ordinary potential](../../feasibility/ordinary.md) and the [prescribed orders](../../../mixing/README.md#which-branches-are-impossible) at unit activity. Coordinates are local to a state, with symbols $0,1,2,3,4$ in directions $X,Y,-Y,Z,-Z$. An upward crossing at level $h$ means $V(x)<h\le V(x_i)$. Throughout, $-4000\le h\le0$.

[Sharp conditional maxima](peaks.md) are available for both turns at every eligible hole.

At exit 2 a [physical one-hole example](witness.md) exceeds 0.245213 in the local coefficient even with an arbitrarily long continuation.

## A complete list of crossing exits for one hole

Suppose $x$ has all five children and exactly one missing site $w$ among the seventeen visible second-shell offsets. Its incoming symbol must be zero. The possible exits are precisely these.

| Exit | Condition on $w$ | Number of possible holes |
|---|---|---:|
| 0 | Adjacent to $X$ | 5 |
| 1 | Not adjacent to $Y$ | 12 |
| 2 | Not adjacent to $-Y$ | 12 |

Exit 0 crosses whenever listed. Either of the listed turns can cross or fail to cross independently. The same examples work at all the indicated levels, and all crossing exits can have arbitrarily long continuations in the same region. These are statements about physical edges. They do not assert occurrence at stationarity.

**Incoming geometry.** On a turn, the predecessor's back vertex is missing at $-X-Y$. If the preceding order put straight before this turn, $-X+Y$ is missing too. The only remaining possibility is two consecutive symbol 2 turns. Those turns follow three sides of a square including the step just before them. The vertex three steps back is then $-Y$, a missing first neighbor. The initial symbol is zero by convention. Thus the row has label $(0,5)$, and the ordinary star bounds give $V<-145000$. If the symbol immediately before this zero was 2, then $w=-X-Y$ by deletion of an earlier sibling.

Every child loses one of its five children exactly when it is adjacent to $w$. Earlier sibling deletions do not affect this shell. The ordinary star bounds put $(0,4)$ at zero and every $(0,5),(3,5),(4,5)$ and $(i,4)$ with $i\ne0$ below $-145000$. This proves necessity. A one-hole row itself cannot be the destination of a crossing.

### A sufficient local test for exit 2

In the source frame let $A=X-Y$ and $B=-Y-Z$. When the symbol 2 child has degree five its potential is
$$
V_2=-200206+994072m_A-483356m_B.
$$
Both sites have lost their other inward neighbor in the ordered recursion. If $A$ has no shell-three neighbor, it is a leaf at this child. Let $p$ be the child occupation and $q$ the probability that $B$ is occupied conditional on vacancy of the child center. Then $q\le1/2$, $m_A=(1-p)/2$, $m_B=q(1-p)$. The odds $p/(1-p)$ are bounded by the probability of vacancy of just $A,B$ after deleting the child center, which equals $(1-q)/2$. Therefore
$$
V_2\ge-200206+\frac{497036-483356q}{1+(1-q)/2}\ge4080.4 .
$$
The second inequality follows at the endpoints of the fractional linear function. This test works for arbitrary remaining geometry.

### Simultaneous constructions

Enter the center first from $-X$. Use the specified core minus $w$. All coordinates below are in the source frame unless stated otherwise. Take induced graphs, truncating rays at any sufficiently large distance.

* For a crossing at exit 0 continue straight along $X$. If $w=2X$, use $X+Z$ and then $jX+Z$ for $j\ge2$.
* For an eligible exit 1, its five children survive and its other possible sites at distance two have nonnegative first coordinate in its own frame. For a crossing include the six sites indexed $0,2,4,8,10,12$ in the table below, transformed to the source frame by $(a,b,c)\mapsto(b,1+a,-c)$. Add $-2X-Z,-X-2Z,-3Z,X-2Z$. Extend $3Y$ by the ray $jY$, $j\ge4$, and include the four transverse leaves $4Y\pm X,4Y\pm Z$. To disable this crossing omit all these additions. The isolated child star then has potential $-7821004/33$.
* For a crossing at an eligible exit 2 extend $-2Y$ by the ray $-jY$, $j\ge3$. The site $A$ stays a leaf. To disable this crossing add $2X-Y$. After deleting $A$, this added site has at most one remaining neighbor, $2X$. Its occupation is at least $1/3$, so the occupation of $A$ conditional on vacancy of the child center is at most $2/5$ by the odds recursion. Meanwhile $B$ is a leaf. Hence $V_2\le-200206+994072(2/5)-483356/2<-4000$.

For the positive exit 1 construction the sites $C=-X-Z,D=-2Z,E=X-Z$ can survive from the source core. They interact with the four additional sites and must be included in the count. After stepping to $Y$, the retained ball around $Y$ and these at most seven exterior sites connect to the rest only through $4Y$, which touches $3Y$ alone. The odds $r$ at $4Y$ in its decorated ray satisfy $0\le r\le1/16$ by the four leaves. The potential at $Y$ is $(n_0+r n_1)/(d_0+r d_1)$, with counts corresponding to vacancy and occupation of $4Y$. For occupations $i,j,k$ of $C,D,E$, force missing sites vacant and multiply the count on the ball by $(2-i)(2-\max(i,j))(2-j)(2-\max(j,k))$. These factors sum over the four additional sites. Block shell index 2 if $i=1$, index 4 if $j=1$, and index 12 when $4Y$ is occupied.

| Missing among $C,D,E$ | $n_0$ | $d_0$ | $n_1$ | $d_1$ |
|---|---:|---:|---:|---:|
| None | 9547348 | 13576 | -69960892 | 7608 |
| $C$ | 80707424 | 11648 | -12086984 | 6512 |
| $D$ | 23563620 | 12264 | -50234904 | 6864 |
| $E$ | 8700944 | 8832 | -43352930 | 4948 |

Both endpoints of the interval for $r$ give $V_1>368$ in all four cases. The checker enumerates the at most seven exterior sites directly, also checking the attachments for every combination of choices. The additions for exits 0 and 1 avoid neighbors of $A,B$. When an exit is ineligible omit its additions. The indicated paths to the rays continue to exist after deleting earlier siblings, since all steps increase distance from the source. Taking limits gives infinite continuations.

## Exact shell classification at every $(1,5)$ row

This section applies with any source geometry. Symbol 1 is last, leaving thirteen possible visible second-shell sites. Number them lexicographically in the **current** frame.

| Index | Site | Index | Site | Index | Site |
|---:|---|---:|---|---:|---|
| 0 | $(0,-2,0)$ | 5 | $(0,1,-1)$ | 10 | $(1,0,1)$ |
| 1 | $(0,-1,-1)$ | 6 | $(0,1,1)$ | 11 | $(1,1,0)$ |
| 2 | $(0,-1,1)$ | 7 | $(0,2,0)$ | 12 | $(2,0,0)$ |
| 3 | $(0,0,-2)$ | 8 | $(1,-1,0)$ | | |
| 4 | $(0,0,2)$ | 9 | $(1,0,-1)$ | | |

Let $d_i$ be the number of children at the successor reached by exit $i$. The counts are of distinct **physical sets of present sites** that permit the indicated potential for some exterior.

| Potential | $d_4=0$ | $d_4=1$ | $d_4=2$ | Total |
|---|---:|---:|---:|---:|
| $V\ge-4000$ | 32 | 16 | 2 | 50 |
| $V\ge0$ | 9 | 9 | 0 | 18 |

Every listed set contains $0,2,8$ and at least two of $4,10,12$. Sites $1,9$ are absent. Thus $d_2=3$, all $d_i\le4$, and the successors at 2 and 4 both have potential zero. For $V\ge0$ both $4,12$ must be present. The [checker](holes.py) prints [every admissible physical shell mask](checked.log) and a realizing set of third-shell sites with the optional argument `--witnesses`. Bit $j$ of each hexadecimal mask denotes index $j$.

### Counting with a prescribed physical site

Let $U(F),D(F)$ be the potential numerator and the independent-set count when the free shell is $F$. The occupied center contributes $2^{|F|}$ configurations. With the center vacant and neighbor mask $m$ there are $2^{|F\setminus N(m)|}$ configurations, where $N(m)$ here denotes the neighbors of the selected first-shell sites. Weight each by
$$
-174476-602664\mathbf1_{2\in m}+607393\mathbf1_{4\in m}
-267370\mathbf1_{\{0,3\}\subseteq m}
$$
using the empty mask for an occupied center. The 8,192 free sets give 16 and 4 possibilities at the two thresholds. Conditioning on the exterior shows that the actual set must contain one of these free sets, leaving 512 and 256 candidates.

To force a subset $R$ of the **present** shell $A$, retain in addition the entire set $E$ of potential third-shell neighbors of $R$. Condition only outside the center, first shell, second shell and $E$. Missing vertices have already been removed. Occupied spins of the fixed feasible exterior delete all their neighbors in the retained graph. No fixed spin can block the center, a first neighbor, or any site of $R$, since every neighbor of these sites is retained or absent. Let $F$ be the remaining free shell, so $R\subseteq F\subseteq A$, and let $T\subseteq E$ remain available. Vacant pins have no further effect. All sites of $T$ are odd, and their only possible edges within the retained graph go to $F$. The conditional unnormalized excess at level $h$ is therefore
$$
\sum_{S\subseteq T}\big[U(F\setminus N(S))-hD(F\setminus N(S))\big].
$$
Here $S$ is precisely the occupied part of $T$. All feasible exterior pin patterns are covered, with no independence assumption on their probabilities. A nonnegative physical excess requires this sum to be nonnegative for some $F,T$. Strict exclusion persists in physical limits because the list of conditional ratios is finite.

First take $R=\{1\}$ and $R=\{9\}$ separately. For either choice the sum is strictly negative at $-4000$ for every eligible $F,T$. This leaves 128 and 64 candidates. Now take $R=A\cap\{3,5,6,7,11\}$. Run the sum for every candidate $F$ with the same intersection and all $T$, using subset summation. Keeping every $A$ with at least one successful $F\subseteq A$ gives precisely the same family as requiring success at $F=A$. This equality is checked separately at both thresholds.

For sufficiency take the induced ball with shell $A$ and attach just the successful $T$. It realizes the sum with no exterior pins. To enter this graph physically, start at $-X$ in the source frame, choose the source center first, then take its symbol 1 exit. Transform the prescribed sites by the map above. The deleted source center, back vertex and other neighbors do not intersect the retained graph. This proves exactness for arbitrary finite induced regions and their closure. Some witnesses are finite dead ends, and no claim of stationary attainability is needed.

### A restriction on the incoming history

On a stationary upward crossing into $(1,5)$ the last three symbols, including the crossing, must be **001 or 221**. In the second case the source is $(2,4)$ missing $-Y$.

Indeed let the source be at zero, with incoming symbol $q$. The destination requires $-X+Y$ as a first neighbor. If $q\ne0$, this site was straight ahead at $-X$, so the last two symbols before the crossing must be 22 to preserve it. This loses the source neighbor $-Y$ by the square argument. Three or fewer children give zero potential at incoming 2, hence exactly four are needed.

If $q=0$, a crossing needs all five source neighbors since every smaller such row has zero potential. The required shell site 0 at the destination is $-2X+Y$. If the step into $-X$ was a turn, repeat the preceding argument one step earlier. The two symbols preceding $q$ must then be 22. In that case the four predecessor positions of the source are $-X,-2X,-2X-Y,-X-Y$. If arrival at $-2X-Y$ was a turn, the next earlier vertex was $-X$, a revisit. If it was straight, the next earlier vertex was $-Y$, a missing first neighbor. This excludes both possibilities whenever there is sufficient past. Under stationarity one may test the edge after any fixed number of preceding steps.

## A two-step branching bound

For $p$ the current occupation and $p_i$ the ordered child occupations, the length-two sum of true path weights obeys
$$
D_2=p\sum_i d_i p_i <
\begin{cases}
0.643 & V\ge-4000,\\
0.612 & V\ge0.
\end{cases}
$$
These bounds hold at $(1,5)$, without any assumed step law.

The [ordinary conditional count](../outside.md) for symbol 4 yields $p_4\ge0.46$ at either threshold. The checker repeats it on every free set, with $u,v$ the counts of vacancy of the center and neighbors 0 and 2, respectively with and without imposing occupancy of neighbor 4. It checks $5000000u-2300000v\ge9(U+4000D)$ before averaging.

Sort the first four degrees decreasingly, keeping $p_i$ paired with its degree. The classification verifies coordinatewise upper bounds $b$ and a bound $t$ for $d_4$.

| Case | $b$ | $t$ | $c$ |
|---|---|---:|---:|
| $V\ge-4000$, $d_4\le1$ | $(4,4,4,3)$ | 1 | 0.643 |
| $V\ge-4000$, $d_4=2$ | $(3,3,3,2)$ | 2 | 0.643 |
| $V\ge0$ | $(4,4,3,3)$ | 1 | 0.612 |

Put $q_i=1-p_i$, $q=q_4\le0.54$, $a=\sum b_i+t-c$. Since $p/(1-p)=\prod_i q_i$, it suffices to bound
$$
q\prod_{i<4}q_i\left(a-tq-\sum_{i<4}b_i q_i\right)<c.
$$
When the bracket is positive, arithmetic-geometric mean on the bracket and the four terms $b_iq_i$ bounds the left side by $q((a-tq)/5)^5/\prod b_i$. It increases up to $0.54$ since $a>6t(0.54)$. The three endpoint comparisons are rational.

Run `python3 -B holes.py` with Python 3.11 or later. The calculation uses only the standard library and exact integers or fractions.

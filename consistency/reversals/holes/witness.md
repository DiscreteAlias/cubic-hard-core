# A physical crossing with one missing site at the source

At activity one, the implication $V\ge 0\Rightarrow p\sum_i p_i\le0.2332$ fails at a symbol 2 turn even with a single site missing from the source's second shell. Both examples below have $V_{\rm source}<-145000$. Their destination has five children and positive potential. The first has the entire fourteen-site second shell allowed after $(0,2)$.

| Visible destination shell | Destination $V$ | $p\sum_i p_i$ | Uniform lower bound with an outgoing ray |
|---|---:|---:|---:|
| 14 sites | $308745534546/2108879479$ | $0.24503016\ldots$ | $0.245019$ |
| 10 sites | $381147533/29346141$ | $0.24522360\ldots$ | $0.245213$ |

These examples give lower bounds on a physical optimum. Neither reaches $0.245697$ or establishes stationary recurrence.

## Graphs

Use **source coordinates**. Enter the origin from $-X$ first, with incoming symbol zero. Include the origin, all six neighbors and the seventeen visible second-shell sites except $-2Z$. Thus $-2X$ is omitted as well. At exit 2 delete the origin, $X$ and $-Z$. The destination $C=-Y$ has neighbors in symbol order
$$
D=(-2Y,X-Y,-X-Y,-Y-Z,-Y+Z).
$$
Write $R$ for the twelve possible visible source second-shell sites outside $D$, including the hole before deletion. Number each of the following sets in lexicographic order starting at zero.

* $U$ contains all thirteen source shell-three sites adjacent to $D$.
* $W$ contains the 24 other shell-three sites adjacent to $R$.
* $H$ contains the 25 shell-four sites adjacent to $U$.

Add exactly the subsets specified below and the optional fifth-shell point. Bit $j$ set means include site $j$. Take all induced edges.

| Visible destination shell | $U$ | $W$ | $H$ | Extra point |
|---|---:|---:|---:|---|
| 14 sites | 8191 | 350665 | 29786712 | None |
| 10 sites | 3822 | 4289231 | 8791040 | $(0,-2,3)$ |

The destination's second shell consists of the selected $U$ and the retained source neighbor $Z$. The coordinates $(a,b,c)$ in its frame map to $(b,-1-a,-c)$.

## Exact checks

Run `python3 -B witness.py` with Python 3.10 or later in this directory. An [optional numerical search](search.cpp) proposed the masks. It optimizes over a restricted family with no edges between the selected $W$ and $H$. The search is unnecessary for the [recorded replay](witness.log). All acceptance tests use integers or fractions.

Enumerate the $2^{16}$ subsets of the present source second shell. Free $W$ sites contribute two choices each because neither example has an edge between the selected $W$ and $H$. For each occupied subset of $U$ and choice at the optional fifth-shell point, count the unblocked $H$ sites in the same way. Subset summation gives the count for every available subset of $U$. This leaves only the first shell and source center to sum, or the three remaining first-shell sites after taking the turn.

The destination neighbor order is $(2,0,4,3,1)$. Let $E_i$ count vacancy of $C$ and the first $i$ ordered neighbors. Then $p=E_5/(E_0+E_5)$ by the flip at $C$, and $p_i=1-E_{i+1}/E_i$ for $0\le i<5$. The [two-pair test](../audit/four/README.md) $17P(q,u)\ge2P(q,s)$ uses $q=D_0,u=U_{10},s=U_7$ in the source lists. The unnormalized pair masses are $(298007168,2191547968)$ and $(45649344,195640416)$ respectively.

In the fourteen-site example vacate $D_2$ and occupy $U_{10},U_6$. The odds at $U_0$ are $38783/61515$. For all 45 pairs of occupied sites at distance four the odds lie between $22021823/37402958$ and $2/3$. The query has one free neighbor after the vacancy, as required for the comparison interval $[1/2,32/33]$.

## Arbitrarily long continuations

Extend $3Y$ by a ray $jY$ for $4\le j\le L$. The path
$$
C,\ -Y+Z,\ Z,\ Y+Z,\ Y,\ 2Y,\ 3Y,\ 4Y,\ldots
$$
has no chords, so earlier sibling deletions cannot remove a later vertex. A straight prefix from $-kX$ is also possible since straight comes first and every earlier prefix vertex is deleted on arrival.

The additional ray touches the original graph only at $3Y=W_{14}$. Every local count becomes $a+rb$ up to a common factor, where $a$ is the original count, $b$ the count after deleting $3Y$, and $r\ge0$ the occupation odds at $4Y$ on the detached ray. The potential inequalities hold for both counts. For the coefficient bound $c$, substitute these affine $E_i$ into
$$
E_5\sum_{i=0}^4(E_i-E_{i+1})\prod_{j\ne i,\,0\le j<5}E_j
-c(E_0+E_5)\prod_{j=0}^4E_j.
$$
The checker verifies positivity of all seven coefficients in $r$ at the stated uniform thresholds, proving both strict bounds for every finite truncation and its limit.

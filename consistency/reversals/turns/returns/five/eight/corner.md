# A first return concentrated at length eight

At unit activity there is a 119-site finite induced region with an actual pair completion ending at a state $s$ such that
$$
 (R_1+\dots+R_7)\mathbf1(s)=0,\qquad
 0.032334623761 < (R_8g_7)(s)/g_7(s) < 0.032334623762 .
$$
Here $g_7$ is the [adjusted seven-step height](../adjusted/README.md). In the [first pressure height](../pressure.md) the corresponding open interval is $(0.027756772474,0.027756772475)$. Positivity gives
$$
 (R_8g)(s)/g(s)>0.013878386237
$$
whenever $h\le g\le 2h$ up to a constant rescaling. This rules out the proposed 0.01265 for every such height at step eight alone. The coincidence of zero earlier mass with a large eighth term makes a **cumulative** estimate particularly relevant.

## Why there is no earlier charge

[The verifier](corner.py) lists 12 sites followed by six layers $z=-5,\ldots,0$. The six entries per layer correspond to $y=0,\ldots,5$ and bit $x$ gives membership of $(x,y,z)$. Take every induced nearest-neighbor edge. Start at $(-2,-1,0)$ with $(-1,-1,0)$ first, giving it frame $(X,Z,-Y)$ and row zero. Symbols 4 and 1 reach $(-1,0,0)$ and the origin in rows 100292 and 102554. Both sources have five children. The first turn deletes the earlier sibling $(0,-1,0)$, and the origin is the last child of its parent. The parent's occupation is
$$
 \frac{43559118810848266564}{329758242019531092319}\in[0.115,0.335].
$$
Hence the origin is a genuine completion endpoint, with standard frame, the after flag and three actual children.

Every subsequent full source must have degree six in the residual graph at $s$, since its predecessor is removed before it acts and no vertices are added. Of the 23 degree-six sites, $(1,2,-1)$ has no degree-six neighbor. The other 22 lie at Manhattan distance six (10 sites) or seven (12 sites). The origin is nonfull. Thus the first possible consecutive full sources are at depths six and seven. Their completion is on edge eight. Any such prefix up to the marked source must be a shortest lattice path.

## The exact sum

Use F for a full source and N for any other source. The word records all eight sources and omits the terminal child. Each entry in the last two columns is a strict lower endpoint. Adding $10^{-12}$ gives a strict upper endpoint.

| Word | Eighth marks | Children | Contribution in $g_7$ | Contribution in $h$ |
|---|---:|---:|---:|---:|
| NNNNNNFF | 334 | 1670 | 0.027626373330 | 0.023704622316 |
| NNNNFNFF | 89 | 445 | 0.004708250431 | 0.004052150157 |
| Total | 423 | 2115 | 0.032334623761 | 0.027756772474 |

In particular, even the first word alone violates all three original separate allowances for the seven-step fit. The [output](corner.log) also includes first returns of lengths nine and ten, excluding all earlier completions.

At each node delete all earlier siblings on the branch. The [counter](counts.cpp) splits on the least indexed remaining vertex $v$ and adds the independent-set counts after deleting $v$ or its closed neighborhood. All counts are bounded by $2^{119}$ and fit unsigned 128 bits. Cache hits require equality of the whole vertex mask. The driver uses integer ratios for the occupations and the same 56-term logarithm enclosure as the [small example](README.md#two-counting-methods). For each word and the total it checks strict endpoints by cross multiplication. The [joint replay](replay.sh) runs all three regions.

# Where the other upward crossings must occur

The [passage theorem](../README.md) forces upward crossings outside the symbol pair $(0,2)$. At each level $-145000<h\le0$ these crossings have probability greater than $1/100000$ per step. The following restrictions apply simultaneously to their locations.

| Level $h$ | For an upward crossing outside $(0,2)$ from a full forward two-ball, the number of exterior sites touching the core must be at least |
|---|---:|
| $[-139900,0]$ | 2 |
| $[-77630,0]$ | 3 |
| $[-29952,0]$ | 4 |
| $[-11601,0]$ | 5 |

In particular each such crossing of zero must start either at an incomplete two-ball or at a full one with at least five exterior sites. Integrating the first row over levels shows that the expected positive variation on edges **both outside the one-gate event and outside symbol pair $(0,2)$** is greater than $139900/100000=1.399$ per step. This conclusion concerns actual increases, complementing the [shortfall estimate](README.md).

The [conditional probability test](../outside.md) uses these same counts differently. It forces upward crossings near zero with both endpoints incomplete, regardless of the symbol pair.

## Proof

A full forward two-ball requires incoming symbol zero by the [missing back vertex argument](../match.md). Each child has degree five. The [conditional star calculation](../README.md#two-sets-of-rows) gives $V<-145000$ at the destinations of symbols $0,3,4$. With symbol 2 exempted, only symbol 1 can cross any listed level.

Symbol 1 is last. At this child the old root and its other neighbors have been deleted. In the child's frame, the visible second-shell sites with negative first coordinate are therefore gone. The remaining thirteen possible offsets, with nonnegative first coordinate, all have distance three from the old center. Each lies next to at least one core vertex. Thus the number present is no larger than the number of exterior sites touching the old core.

Condition on all spins outside this child's two-ball. Its first shell is intact. Outer sites adjacent to an occupied exterior spin are forced vacant, and the remaining subset of the thirteen sites is free. The conditional hard-core law is uniform on this reduced graph. For a fixed free set $B$, the center-occupied configurations number $2^{|B|}$. For a vacant center and an occupied neighbor mask $S$, the count is $2^{|B\setminus N(S)|}$. Weight by the potential polynomial for label $(1,5)$ and divide by the total count.

[The exact check](cross.py) enumerates all 8,192 free sets. For at most one, two, three or four free sites the potential is strictly below the respective level in the table. Conditional averaging and physical limits preserve these finite strict bounds. Five free sites suffice for a positive value in this conditional calculation. This last fact does not assert positive frequency at stationarity.

Run `python3 -B consistency/reversals/gates/cross.py` at the repository root.

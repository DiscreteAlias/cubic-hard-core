# Independent check of the complete-turn bound

For the [four-arm estimate](README.md) at unit activity and $\gamma=1.1153$, the following checks reproduce the cap **0.999982** using forward histories and multilinear interpolation.

## Which corners can be charged?

The [forward enumeration](forward.py) starts with one incoming symbol and follows four moves in fixed lattice coordinates. Each move rules out the current vertex, its back neighbor and its earlier neighbors in the prescribed order. After rotating the accumulated deletions into the source frame, try each missing arm and every subset of the remaining visible shell. This covers every source with at least five preceding edges, since earlier history can only remove more sites.

There are 21 maximal masks and 204,800 labeled shells. Of these, 114,969 have at least one marked route, with 547 profiles of arm degrees and marked counts. All but one profile have independent arm bounds summing to at most 0.999063. The exceptional profile $((3,2),(3,2),(3,3),(5,0))$ occurs 25 times.

For 20 cases a corner marked on both arms comes first on the later arm, with two marks on the earlier arm and three on the later. In two cases the counts are reversed. In the remaining three cases the earlier arm has three marks and shares distinct corners with two later arms. Each shared corner is second on its later arm, after an unmarked exit. Thus each charged coordinate can be placed in the indicated position of the corresponding polynomial.

## Numerical comparisons

For an arm with $d>0$ exits let $x_i$ be the ordered exit occupations, $c_i\in\{1,\gamma\}$ their multipliers, $q=\prod_i(1-x_i)$ and $t=(q\prod_i c_i)^{1/d}$. By arithmetic-geometric mean, $\sum_i c_i x_i\le\sum_i c_i-dt$. To bound $q\sum_i c_i x_i/(1+q)$ by $C$, maximize $t^d(\sum_i c_i-C-dt)$ for $t\ge0$. The [integer check](box.py) verifies
$$
(\sum_i c_i-C)^{d+1}\le (d+1)^{d+1}C\prod_i c_i
$$
for every listed cap. A leaf contributes $1/32$.

For each of the six polynomials obtained after clearing the positive arm denominator, the quadratic coefficient in any one coordinate is at most $\gamma$. It is a product of the other vacancies with $c_i$ or with $c_i$ minus a nonnegative fee. The extra term for a second exit is affine in each variable separately. Linear interpolation on an interval of length $1/D$ therefore overestimates the polynomial by at most $\gamma/(4D^2)$. Interpolating in all three coordinates gives a total error at most $3\gamma/(4D^2)$ since each interpolation is a convex average.

Start with $[0,1/2]^3$. When the minimum over the eight corners is too small to cover that error, bisect all three coordinates. Scaling each corner value by $10^6D^4$ gives an integer. All six tests pass on a total of 12,207 final boxes. The three sums are 0.998684, 0.999791 and 0.999982.

## Replay

From this directory with Python 3.11 or later run

~~~sh
python3 -IB forward.py
python3 -IB box.py
~~~

See the [census](forward.log) and [integer checks](box.log). Each pair in the second log gives the number of final boxes and the deepest subdivision level.

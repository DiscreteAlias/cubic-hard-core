# Independent check of the five-site classification

Run `python3 -IB reconstruct.py` here with Python 3.11 or later. The [checker](reconstruct.py) uses only the standard library. Compare with the [recorded output](verified.log).

## Counting and realizing the geometries

Starting with the [walk orders and frame update](../../../../../mixing/README.md#which-branches-are-impossible), enumerate five-element subsets of the ambient distance-two sphere visible from four arms. Test the nine-path threshold and the one-exit shared turn directly. Before accounting for history this gives 28 choices per nonzero hole and none for hole zero.

Generate incoming walks **forward** from a fixed frame with arbitrary initial symbol. Translate and rotate or reflect their deleted sites into the final frame. Allowing any two-step suffix gives an upper bound of 366 distinct labeled choices, since a longer past can only delete more sites. Every choice has a two-step witness starting with previous symbol zero and admitting an arbitrarily long straight approach. Checking three and four steps gives the identical set.

| Incoming symbol | Earlier | Next | Later, retained connection | Cutoff |
|---:|---:|---:|---:|---:|
| 1 | 60 | 15 | 0 | 5 |
| 2 | 58 | 18 | 7 | 11 |
| 3 | 72 | 18 | 0 | 6 |
| 4 | 72 | 12 | 0 | 12 |

Each witness has an isolated ray from $x$. The cutoff witnesses also have an isolated ray from $r$ as in the [classification](../five.md). The checker computes exact minimum lattice distances between infinite coordinate rays. Each ray parameter affects a single coordinate, so minimize the absolute displacement separately in each coordinate and add. This checks past deletions, avoidance of the straight approach and all required separations. Both ordered routes to $x$ keep its ray because each step increases distance from the source, while earlier siblings lie at the same distance as the chosen step.

## Exact response for all 34 cutoff witnesses

Integrating out the rays gives activities $R,S$ at $r,x$ respectively. Each is obtained by iterating $t\mapsto 1/(1+t)$ from one. A staggered perturbation at the tip beyond $r$ changes $R$ at positive speed by the alternating signs of the derivatives. This speed cancels in the normalization.

Remove the center and the first $j$ arms. Enumerate independent sets of the remaining core to obtain $Z_j=A_j(S)+R B_j(S)$. With $C_{jl}=A_j B_l-B_j A_l$,

$$
\partial_R\log(Z_l/Z_j)=\frac{C_{jl}}{Z_jZ_l}.
$$

For an arm with $j$ predecessors, divide this expression with $l=j+1$ by the expression for $(0,4)$, the parent log-odds derivative. At $k$ the numerator polynomial vanishes identically. At $i$ the possible pairs are

| Witnesses | $C_{j,j+1}$ at $i$ | $C_{0,4}$ |
|---:|---:|---:|
| 14 | $4S$ | $80+104S+24S^2$ |
| 6 | $4S$ | $208+288S+80S^2$ |
| 10 | $8S$ | $176+232S+56S^2$ |
| 4 | $11S$ | $80+104S+24S^2$ |

Thus $a_k=0$ and $a_i>0$ for all finite lengths and at $R=S=(\sqrt5-1)/2$. The sole exit gives $F_{ix}=a_i$.

## Finite cross-check

For four length choices in each of the 366 geometries, count independent sets directly on the induced graph including the rays. Perturb the tip beyond $r$ when present and the tip beyond $x$ otherwise. If $\mu_j$ is the tip occupation probability after the same prefix deletions, the normalized arm response is $(\mu_{j+1}-\mu_j)/(\mu_4-\mu_0)$. The checker tests both ordered paths, computes $F_{ix}$ separately and checks each claimed comparison. For the 332 non-cutoff cases these are sample fields. The [general bounds](../five.md) use conditional monotonicity.

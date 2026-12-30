# Where competition from the other arm can disappear

Consider a four-child source with a one-exit arm $i$, whose exit $x$ is shared with $k$. Use the normalized response to a staggered log-activity perturbation at a single distant site. At unit activity, **three is the smallest number of visible second neighbors at which $a_k=0$ can coexist with $F_{ix}=a_i>0$** in this class.

With two visible sites, [joint exterior odds](named.md) force $a_k\ge a_i/7$ for any order. With one visible site the two $x$ arms have no other exits. The same arm formulas, with the second site absent and odds $R$ at $x$ after removing the arms, give earlier-to-later ratio $2(1+R)/(4+R)$ whenever either mass is positive. The response in the second step through $k$ is a different quantity. It [can already vanish at two sites](named.md#a-cutoff-on-the-second-step).

The [earlier example](../response.md#why-the-interval-of-competitors-matters) gives the sharp failure at three sites. Here we vary the fourth arm to obtain one family with three, four and five sites. At five sites it gives **nine paths of length two and $a_i>1/40$** with $a_k=0$. This is a local obstruction to a comparison of two specified branches. The example gives no stationary law or divergent response. The [full classification](five.md) treats all 366 labeled five-site cases at nine paths.

## Induced geometry

Use incoming symbol 2 at the origin and the following ordered children, omitting $Z$.
$$
i=-Y,\qquad m=X,\qquad k=-Z,\qquad l=Y.
$$
Take $x=-Y-Z$, $y=X-Z$, the bridge $X+x$, and the two finite rays
$$
(1+j)X,\qquad x-jY,\qquad 1\le j\le n
$$
for arbitrary $n\ge1$. Add the first $t$ sites of $(X+Y,Y-Z)$ with $t=0,1,2$. Take all induced edges. A straight approach in direction $Y$ ending at $-X$ followed by a turn in direction $X$ realizes this frame and order. The straight steps go first and the final turn in the preceding frame deletes no retained vertex. The source has visible sites $x,y,2X$ and the $t$ additions. The sites other than $2X$ each have two incident arms, making $5+2t$ paths. The only exit at $i$ is $x$. The ray beyond $x$ survives the ordered deletions on both routes to $x$.

Perturb log activity at $(1+n)X$ with the staggered sign positive at even parity. The signal reaches $i$ along the first ray, $m,y,X+x,x,i$ after deleting the source. Once $m$ is deleted the first ray is disconnected. Thus $a_k=a_l=0$. We compute the remaining split explicitly.

## Counting the two prefix graphs

Write $r,s$ for the detached occupation odds at $2X,x-Y$ on their respective rays. Both are in $[1/2,1]$ and the perturbation changes $r$ at positive speed. Divide all weights by the two detached vacant counts. In the graph with the source removed let $Z_j$ be the total weight after also removing the first $j$ arms. Entries in the table are the coefficients of $1,r,s,rs$, in that order.

| Visible sites | $Z_0$ | $Z_1$ | $K$ | $(L,M)$ | Lower bound on $a_i$ |
|---:|---|---|---:|---|---:|
| 3 | 42, 24, 36, 20 | 24, 14, 18, 10 | 12 | 18, 16 | $1/51$ |
| 4 | 54, 36, 46, 30 | 31, 21, 23, 15 | 18 | 18, 16 | $3/136$ |
| 5 | 75, 52, 62, 42 | 44, 31, 31, 21 | 37 | 23, 20 | $111/4343$ |

Indeed keeping the first sites of the rays at weights $r,s$ reduces the computation to counting independent sets on the displayed finite core. Write $Z_j=A_j+B_jr$ for fixed $s$. The table gives $B_1A_0-B_0A_1=K(1+s)$ and $A_0-B_0=L+Ms$. Each $Z_j$ for $j\ge2$ has factor $1+r$ with quotient independent of $r$. The normalized derivative is therefore
$$
a_i=\frac{\partial_r\log(Z_1/Z_0)}{\partial_r\log(Z_4/Z_0)}
=\frac{K(1+s)(1+r)}{(L+Ms)Z_1},\qquad a_m=1-a_i.
$$
The sole exit gives $F_{ix}=a_i$. These statements are about normalized responses, so the size of the nonzero derivative of $r$ cancels.

For $Z_1=a+br+cs+drs$ we have $a>b,c>d$, so the ratio increases in $r$. It decreases in $s$ because $L(c+dr)>(L-M)(a+br)$, as is seen by differentiating. Evaluation at $(1/2,1)$ gives the last column. The result persists along arbitrarily long rays, where $r,s$ converge to $(\sqrt5-1)/2$. The normalization is performed in finite volumes before taking this limit.

Run `python3 -B consistency/reversals/turns/signed/threshold.py` for the [counts and order checks](threshold.py) and compare with the [recorded output](threshold.log).

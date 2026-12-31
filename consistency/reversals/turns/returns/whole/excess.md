# How much of a return can still cause expansion?

The [endpoint comparison](../../transfer/README.md) sharpens the coefficient below to 498 for returns between retained endpoints, and gives shorter intervals for the excess tests.

Consider the [complete-turn weight](README.md#a-weight-for-overlapping-pairs) at activity one with $\gamma=1.1153$. Use the first returns of $E_{9,6}$, retaining endpoints with a two-edge continuation as in the [restricted operator](../continuation/README.md). Write $h=h_0$ for the fresh weight. For a first return $\xi$ to $y$ let
$$
G(\xi)=\prod_{z\prec y} C_z,\qquad
X_\tau(\xi)=\left(1-\tau\sqrt{\gamma/G(\xi)}\right)_+.
$$
Start the record afresh at each completion. The factors $C_z$ use the actual ordered occupations, including the signed changes and the loss from disagreement of the two distributions on arms.

**Necessary gaps.** At zero score the following fractions of all completions must have a next completion **4 through 20,000** edges later with the indicated product. Here $F$ counts strict ancestors with five children and $L$ those with at most three, starting at the previous completion. Each counted gap must also satisfy the degree constraint in its row.

| $\tau$ | Required $G$ | Required degrees | Fraction greater than |
|---:|---:|---:|---:|
| 0.947 | $1.0002110777$ | $5F>7L$ | $1/252$ |
| 0.9878 | $1.088252681252$ | $5F>7L+2$ | $1/1246$ |

Both rows apply to the same law. In particular more than one in 1,246 completions would have to exceed the higher threshold even after accounting for the losses in the factors $C_z$. Degree counts alone can overestimate this product.

**A sufficient test for mixing.** Either row below would suffice. Check the indicated inequality uniformly on physical starts using only retained first returns of lengths 4 through 20,000. The sum charges a fraction of each return and vanishes on paths below the corresponding threshold.
$$
\sum_\xi w(\xi)h(y)X_\tau(\xi)
\ \le\ \begin{cases}
0.052\, h(s) & \tau=0.947,\\
0.0112\, h(s) & \tau=0.9878.
\end{cases}
$$
These bounds on the remaining sums are **open**. The [different test over lengths 30 through 20,000](../clip/README.md) uses another weight. Its 29-step inequality cannot simply be subtracted from this sum.

## Comparing the two heights

On starts with some two-edge continuation let $U$ be the flag-zero [five-site height](../../shell/full.md). We have
$$
h/U<9.91,\qquad U/h<3.12.
$$
Indeed write $s=\sum t_i$ over the actual children, $p=P(s)$ and $Z=\sum_i p_i$. Then $h=p\sqrt Z$ and
$$
\max\{0.72s,(1-2p)/(1-p)\}\le Z\le s .
$$
The chord of $1-e^{-t}$ between 0 and $\log 2$ proves the first lower bound. The second follows from $1-\prod_i(1-p_i)\le Z$ and the parent's odds equation.

Group the 359,219 possible rows by their number $d$ of legal exits and the maximum $m$ of that number on any legal child. At each of the 71 slopes take the least and greatest intercepts over the group. For a grid cell $[j/200,(j+1)/200]$, the [integer mesh](../../audit/README.md#flags-slopes-and-integer-comparisons) gives an interval for both $p$ and $T(s)$. For a lower bound on $U$, minimize every line with the least intercept on the interval for $T$, then take the smallest result. For an upper bound, maximize each line with the greatest intercept and take the smallest of those maxima. Use the upper endpoint for $p$ in the decreasing lower bound on $Z$. This gives both squared ratio bounds by rational operations.

Use cells starting at indices 6 through $\min(139d,694)-1$ since each $t_i$ lies between 0.030768 and 0.693148. Omit cells only when their entire occupation interval lies outside
$$
\frac{33}{33+65\cdot 2^{d-1}}\le p\le\frac{2^m}{1+2^{m+1}}.
$$
At least one child has a child, so its vacancy is at least $33/65$. Each other vacancy is at least $1/2$, and every child vacancy is at most $2^m/(1+2^m)$.

## Keeping the excess only

By the [prefix estimate](../README.md#what-the-factor-40-buys), with $q=0.99929867$, the retained returns satisfy
$$
\sum_\xi q^{-|\xi|}w(\xi)h(y)\le40(9.91)(3.12)h(s)<1240h(s).
$$
The ordinary sum beyond 20,000 thus has factor at most $1240q^{20001}<0.001$. For all returns, the [path identity](README.md#first-returns-without-a-horizon) gives
$$
\sum_\xi w(\xi)h(y)(1-X_\tau(\xi))\le \tau h(s)
$$
since $1-X_\tau\le\tau\sqrt{\gamma/G}$ and the corresponding transition probabilities sum to at most one.

Put $a=1.235440$, $l=0.741264$. We have $G\le a^F l^L$ and $a^7 l^5<1$. If $5F\le7L$, then $G\le1$, and if $5F\le7L+2$, then $G\le a^{2/5}$. These are below the respective thresholds $\gamma\tau^2$. The last two ancestors have four and at most three children, so lengths two and three give $G\le al<1$. Adding the uncharged part, the proposed bound and the strict tail proves the sufficient test by the [restricted criterion](../continuation/README.md#a-check-on-the-equivalences).

## Frequency argument

Divide each return in the indicated range with $G>\gamma\tau^2$ by $b$, and leave the others unchanged. The part with multiplier $1-X_\tau$ still has factor at most $\tau$. For the rest use a single discounted budget of 1240 on both ranges. The factor is at most
$$
\tau+1240\max(q^4/b,q^{20001})\le r.
$$

| $\tau$ | $b$ | $r$ | $n$ |
|---:|---:|---:|---:|
| 0.947 | 330,000 | 0.95075 | 252 |
| 0.9878 | 1,240,000 | 0.98880 | 1,246 |

Here $br^n<1$. Apply the [stationary entropy argument](../continuation/README.md#gap-frequencies) with these selected gaps. If $e$ is the frequency of completions and $g$ that of selected gaps, then $\sigma+e\log(1/r)-g\log b\le0$. The threshold is strict. In passing from finite approximants to a fixed prefix the tilted inequality can also be proved directly on the limiting tree. The local bounds, physical height comparisons and record identity pass by continuity with the discrete labels fixed. Apply the threshold and split the sum only after this passage. Thus $g/e>1/n$ at zero score, using $e>1/5258$.

## Replay

Use the walk and five-site table from the [five-site calculation](../../shell/full.md#replay). From this directory run

~~~sh
python3 -IB ../../audit/grid.py > grid.txt
python3 -IB excess.py walk.txt five.bin grid.txt
~~~

The [recorded run](excess.log) checks the rational implications and both height ratios. It uses the earlier corner and five-site estimates as inputs.

# First returns with a two-edge continuation

At activity one, deleting returns whose endpoint has no two-edge continuation preserves the strong spatial mixing criterion. It also improves the gap bounds for the same short-return rates. For a physical stationary law of score zero, write $e$ for the frequency of the event $E_{9,6}$ and $g_I$ for the frequency of a completion followed by the **next** completion at a gap in $I$. Then

| Gap $I$ in edges | $g_I/e$ | $g_I$ per step |
|---|---:|---:|
| 13 through 40,000 | $>1/208$ | $>1/1093664$ |
| 16 through 40,000 | $>1/2753$ | $>1/14475274$ |
| 17 through 40,000 | $>1/8277$ | $>1/43520466$ |

The estimates are nested. This does not settle contraction for all lengths.

## Events and block boundaries

Use the [first-return convention](../README.md) and the prescribed ordered recursion on all finite induced cubic regions, retaining the true occupation, frame and walk row at each occurrence. Start at any occurrence with at least five preceding edges. Descendants remain in this family. For paths multiply occupations over strict ancestors and retain separate copies of paths to the same site.

A source has four children and a nonzero incoming symbol. It is exempt ($S$) if there are at most eight two-edge paths or at most five distinct two-edge destinations. The event starts outside $S$ at a source, takes a turn of symbol $j\ne0$, then reaches a site touching another present child of the source. The turning arm must have at most three exits. With three exits it must lack symbol 0 for $j=1$ and symbol 3 for $j=3$.

Take a two-edge block at $S$ and a single ordinary edge elsewhere, without shortening blocks at the horizon. At boundaries use only records reachable from a fresh start. Keep both the ordinary flag and the mask of corners pending for the event. On an ordinary edge the outgoing flag and pending mask agree. A two-edge block resets the flag, yet its second edge may establish a pending mask. Its first edge cannot complete the event because it leaves a four-child vertex. Its second cannot complete the event because the first edge started at an exempt source. Thus every completion is an ordinary edge. Since the arm has at most three children, it sends both records to zero. An ordinary penalty counts a genuine completion. Thin the remaining completions once by $1/40$.

Let $U$ denote the five-site height at the current flag, and at a fresh start use flag zero. The [five-site inequalities](../../shell/full.md) bound the sum of block masses
$$
w(\gamma)40^{-\mathbf1_{\text{completion}}} U_{\rm out}/U_{\rm in}
$$
by $q^d$ for block length $d$, where $q=99929867/10^8$. After dividing by $q^d$ the masses are substochastic. First completions form a prefix-free family of whole blocks. With $R_k$ summing the plain path weights to first completions of length $k$, this gives
$$
\sum_{k\ge2}q^{-k} R_kU\le40U.
$$
Likewise unfinished paths of length $n$ have total plain weight at most $C_0q^n$. Those cutting a block have one extra edge of total weight at most $5/2$ after a boundary at $n-1$. These two estimates use the global bounds $3\cdot10^{-6}\le U\le0.65$.

## A check on the equivalences

Write $R=\sum_k R_k$. Its powers count successive completions since both records reset and adjacent events cannot share an edge. If $Rh\le\eta h$ for a bounded $h$ with $\inf h>0$ and $0\le\eta<1$, decomposing by the number of completions and summing the unfinished suffix gives
$$
\sum_{n\ge0} D_n(s)\le
\frac{(\sup h) C_0}{(\inf h)(1-\eta)(1-q)}
$$
for the plain level sums $D_n$. The initial five levels cost a fixed factor. This bounds the absolute response because its endpoint factor is at most $1/2$. The physical response criterion then gives strong spatial mixing. Conversely, mixing gives exponentially small $D_n$ uniformly, so $R^j\mathbf1\le\sum_{n\ge2j}D_n$ contracts for some $j$. A contracting power gives $h=\sum_{a<j}R^a\mathbf1$ by telescoping.

For the local formulation let $P,F$ sum the thinned masses on unfinished and completing blocks respectively, and $J$ evaluate at a fresh start. Then $\|P\|_\infty\le q$ and
$$
J(I-P)^{-1}Ff=\frac{R(Uf)}{40U}.
$$
So $u\ge Pu+Ff$, $40Ju\le\eta f$ is equivalent to the return criterion, with bounded $u\ge0$ and bounded $f$ with $\inf f>0$. Necessity uses $f=h/U$ and equality in the first inequality. Sufficiency follows by iteration. For a bounded candidate $v\ge0$ and constant $\delta\ge0$, the tolerance formula is exact since
$$
(v+\delta)-P(v+\delta)-Ff=v-Pv-Ff+\delta(\mathbf1-P\mathbf1).
$$
Multiplying the first local inequality by $40U_{\rm in}$ gives the plain one-block test for $V=40Uu$ and $h=Uf$. The completing edge cancels the factor 40, and an unfinished block has no discount.

Increasing $\eta$ slightly and adding a sufficiently small positive constant to $u$ gives strict uniform slack in both inequalities. The exponential tail above permits finite-depth truncations of the finitely many powers defining $h$, and $\|P\|_\infty<1$ permits truncation of the resolvent. True occupation coordinates must still come from a common physical region.

Now let $A$ consist of occurrences with some two-edge continuation. Define $L_k f=R_k(\mathbf1_A f)$ and $L=\sum_k L_k$. Since $R$ vanishes off $A$ at the start, $(R-L)R=0$, whence
$$
R^j=L^{j-1}R\quad(j\ge1).
$$
Uniform strict contraction of a power is equivalent for $L$ and $R$. Indeed $0\le L\le R$, while $\|L^m\|_\infty<1$ forces $\|L^{am}R\|_\infty\to0$.

## Bounding the height at the retained endpoints

At $y\in A$ let $d$ be the number of exits of the walk row, an upper bound on the actual child count. At least one actual child is a nonleaf. Its occupation is at most $32/65$ because its own child has occupation at least $1/33$. Each other child has vacancy at least $1/2$. The product of the child vacancies, equal to the odds at $y$, therefore lies between
$$
z_d=\frac{33}{65\cdot2^{d-1}}\qquad\text{and}\qquad \frac{32}{33}.
$$
For $B=10^8$ and $t=-\log(1-p(y))$, this implies
$$
\lfloor B(z_d-z_d^2/2)\rfloor\le Bt\le67788000.
$$
The lower bound uses $\log(1+z)\ge z-z^2/2$. For the upper bound the first nine Taylor terms of $\exp(0.67788)$ already exceed $65/33$.

Every actual two-edge continuation requires a walk successor with a nonempty row. On all such rows, the [integer check](check.py) bounds each of the 71 flag-zero lines $D_k+(k-18)t/16$ by testing its smaller endpoint. The least lower value is $4599360/(16B)$, so **$U(y)\ge0.00287$**. This bound is used only at the terminal of $L_k$.

## Gap frequencies

Use the published short-return weights $1/58\le h\le1$ with $R_{\le m}h\le r h$. The same estimate holds for $L_{\le m}$. The prefix-free bound and $40\cdot0.65\cdot58/0.00287<530000=C$ imply
$$
Lh\le Ch,\qquad L_{>40000}h\le Cq^{40001}h<344\cdot10^{-9}h.
$$
For $I=[m+1,40000]$ the following choices satisfy $r+344\cdot10^{-9}+C/b<\rho$ and $b\rho^a<1$.

| $m$ | $r$ | $b$ | $\rho$ | $a$ |
|---:|---:|---:|---:|---:|
| 12 | 0.910 | 120000000 | 0.9144171 | 208 |
| 15 | 0.992 | 1500000000 | 0.9923537 | 2753 |
| 16 | 0.9972 | 4400000000 | 0.9973208 | 8277 |

Thus $(L_{\le m}+b^{-1}L_I+L_{>40000})h\le\rho h$. For a path of length $n\ge2$ write $N$ for the completion count and $M$ for the number of consecutive gaps in $I$. In its prefix of length $n-2$ every completion ends in $A$. For a fixed count in that prefix, iteration through the last completion bounds the sum of $w\rho^{-N}b^{-M}$ on the prefix by a constant. The initial waiting time costs at most $b$ to remove, and the unfinished suffix costs at most $C_0$. Summing over counts costs at most $n+1$. Restoring the last two edges adds at most one completion and cannot remove a gap, so costs at most $(5/2)^2/\rho$.

The resulting uniform bound passes to physical limit trees. At fixed horizon only discrete prefix data and convergent true occupations remain. Use a single approximant for the whole prefix, first rerooting five edges down if needed. No stationary distribution on extra walk labels is required.

Run the stationary law with its conditional mean action as a Markov kernel. Keep the step symbols even when successor states coincide. Given the start and symbol prefix the next state is determined, so the conditional path entropy averaged over starts is at least $n\mathbb E H(a)$ by the chain rule and concavity. Applying log-sum to the weighted paths and dividing by $n$ gives
$$
\sigma+e\log(1/\rho)-g_I\log b\le0.
$$
Indeed the expected completion count is $(n-1)e$ and the gap count differs in expectation from $ng_I$ by at most 40,002, by stationarity. At score zero the six-site theorem gives $e>1/5258$, and $b\rho^a<1$ gives $g_I>e/a$.

## Replay and scope

Run the [checker](check.py) with Python 3.11 or later using the memory-ten walk and the full five-site refit from the [shell calculation](../../shell/full.md#replay).

~~~sh
python3 -IB check.py walk.txt five.bin
~~~

The [recorded check](checked.log) verifies both input digests, the new height floor and all old and new gap constants. It also exhausts the block records over every incoming symbol, every nonempty exit subset and either shell classification at every source. This deliberately allows extra geometries. The check takes the walk inclusion proof, five-site block inequalities, physical response criterion and short-return bounds as inputs. It does not regenerate the walk or reverify those numerical sweeps.

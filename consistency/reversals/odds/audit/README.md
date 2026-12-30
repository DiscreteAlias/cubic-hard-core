# The mixture already fails on pairs within radius two

The [two nested graphs](../mixture.md) have identical neighborhoods through radius three. Their mixture passes all 45 earlier tests and is positively associated in staggered coordinates under every feasible pinning. Nevertheless **single and pair occupation probabilities on seven sites within radius two exclude every individual physical state**, including limits. This holds for every length of the ray.

The point is that two different pins constrain the same hidden degrees. Testing only the interval for the number of free neighbors at the query misses the constraint one step farther out.

## Seven observed sites

Use source coordinates with child center $c=(0,-1,0)$. Write $m(S)$ for the probability that all sites in $S$ are occupied, omitting braces. The seven observed sites are

$$
\begin{aligned}
 w&=(-1,-2,0), & q&=(-1,-1,1), & r&=(0,-2,1), & f&=(2,-1,0),\\
 v&=(-1,-1,0), & d&=(0,-2,0), & h&=(0,-1,1).
\end{aligned}
$$

All have positive mass. The [independent count](verify.py) gives

$$
2m(w,q)+m(d,q)=m(q).
$$

Hence given $q$ occupied and $d$ vacant, the odds at $w$ are one. In a physical graph any surviving neighbor would bound those odds by $32/33$. Indeed after deleting the query, a neighbor has at most five other neighbors and occupation probability at least $1/33$. The only common neighbors of $q,w$ are $v$ and $z=(-1,-2,1)$. Thus

$$
N(w)\subseteq\{v,d,z\}.
$$

For $j=h,f$ let $\rho_j$ be the odds at $w$ given $j$ occupied and $v,d$ vacant. With $W_j,V_j,D_j$ the conditional occupation probabilities of $w,v,d$ given $j$ occupied, put $J_j=P(v,d\text{ occupied}\mid j\text{ occupied})$. Then
$$
\rho_j=\frac{W_j}{1-W_j-V_j-D_j+J_j}.
$$

The triple probabilities in $J_j$ can be avoided. Association of $v,d$ given $h$ occupied and $w$ vacant gives $J_h\ge V_hD_h/(1-W_h)$. Given $d$ occupied, the opposite parities of $v,f$ give $J_f\le D_f m(v,d)/m(d)$. The pair data therefore force

$$
\begin{aligned}
\rho_h&\le \frac{W_h(1-W_h)}{(1-W_h-V_h)(1-W_h-D_h)} < 0.527,\\
\rho_f&\ge \frac{W_f}{1-W_f-V_f-D_f+D_f m(v,d)/m(d)} > 0.9228.
\end{aligned}
$$

The numerical comparisons here and below use exact polynomial inequalities with positive denominators. The first bound forces $z$ present, so $N(w)=\{v,d,z\}$.

## Hidden degrees forced by the two pins

For either pin, delete $w$ and let $R_z$ be the remaining occupation odds at $z$. Then $\rho_j=1/(1+R_z)$. The six possible neighbors of $z$ are $w,q,r$ and

$$
 a=(-2,-2,1),\qquad b=(-1,-3,1),\qquad e=(-1,-2,2).
$$

Let $k$ be the number present among $a,b,e$. Occupying $h$ blocks $q,r$. Occupying $f$ blocks none of the five, since $f$ is five steps from $z$. For each present $i\in\{a,b,e\}$ let $t_i$ be its degree after deleting $z$. These degrees are unchanged by either pin or the vacancies at $v,d,w$. We have $t_a,t_b\le4$ and $t_e\le5$. Each of $a,b$ shares a second neighbor with $w$ besides $z$, and that neighbor is absent by the forced list for $N(w)$.

At activity one a vertex of degree at most $t$ has odds at least $2^{-t}$, by multiplying successive vacancy probabilities of its neighbors, each at least $1/2$. Its vacancy probability is at most $2^t/(1+2^t)$. Under the $h$ pin, $R_z$ is the probability after deleting $z$ that all $k$ sites are vacant. Successive vacancy factors obey these upper bounds even after earlier vacancies. If $k=3$, or if $k=2$ and the two degrees are not $4,5$, then
$$
R_z\le \max\{(16/17)^2,(8/9)(32/33)\},
\qquad \rho_h>0.527 .
$$
This contradicts the first inequality. If $k\le1$, under the $f$ pin the remaining degree of $z$ is at most three, giving $\rho_f\le 8/9$. Hence the remaining possibility is $e$ of degree five and one $s\in\{a,b\}$ of degree four, both degrees measured after deleting $z$.

## The last case is impossible

For the $f$ pin, $R_z$ equals the probability that $q,r,s,e$ are all vacant given $w,f$ occupied. Indeed occupying $w$ deletes exactly the other sites $v,d,z$ that must be removed to compute this probability.

Given $q,f$ occupied, $d$ is unblocked and has occupation probability at least $1/65$. Since $w$ needs $d$ vacant and can then be occupied with probability at most $1/2$, we have $P(w\mid q,f)\le32/65$. With $r,f$ occupied the same argument uses $v$. Applying Bayes' rule and conditional association of the vacancies at $q,r$ gives
$$
 P(q,r\text{ vacant}\mid w,f\text{ occupied})
 \ \ge\prod_{i\in\{q,r\}}\left(1-\frac{32m(i,f)}{65m(w,f)}\right)>0.2875 .
$$
Both factors on the right are positive.

Next impose those two vacancies. The four neighbors of $s$ each have degree at most five after deleting $s$, so its odds are at most $(32/33)^4$. Impose vacancy of $s$ too. Among the five neighbors of $e$, two distinct sites also touch $q$ and $r$, respectively. They are $(-1,-1,2)$ and $(0,-2,2)$. Each has degree at most four after deleting $e$, because its other indicated neighbor is already vacant. The remaining three have degree at most five. This bounds the odds at $e$ by $(16/17)^2(32/33)^3$. Thus
$$
 \rho_f<
 \left(1+\frac{0.2875}{[1+(32/33)^4][1+(16/17)^2(32/33)^3]}\right)^{-1}
 <0.922162 .
$$
This contradicts the lower bound from the pair data.

For physical limits, pass to a subsequence with fixed geometry on these finitely many neighborhoods and convergent local probabilities. The equality in the first test forces the indicated neighbors absent because every other choice gives odds at most $32/33$, uniformly. All pin events used in the argument have positive limiting mass. Feasible fixed independent occupied pins and compatible vacancies have a uniform positive lower bound by successive conditioning at degree at most six. Every subsequent inequality survives the limit. No assumption on the rest of the physical graph is needed.

## A shorter check with higher moments

Keep just the first equality forcing $N(w)\subseteq\{v,d,z\}$. Occupy $h,(1,-1,0),(0,-1,-1)$ and vacate $v,d$. The count puts the odds at $w$ strictly between $0.5057$ and $0.5058$. If $z$ is absent or blocked the odds are one. If $z$ survives and is isolated after deleting $w$, they equal $1/2$. Otherwise they are at least $1/(1+32/33)=33/65$. This version needs moments of order at most five by inclusion-exclusion, and also uses only the child two-ball.

## Independent reconstruction and rays

[verify.py](verify.py) constructs the regions from lattice shells and the published bit mask. Straight arrival from the negative $X$ axis deletes just the prefix, taking the forward step first. Exit 2 deletes the origin, $X$ and $-Z$. Bit 2 of the frame rule is set, so the destination axes are $-Y,X,-Z$ and the neighbor order in symbols is $(2,0,4,3,1)$. The child graphs have 45 and 95 vertices with 68 and 154 edges. Each has the same 39 vertices within graph distance three. The outgoing path to $3Y$ and along the positive $Y$ axis is induced. The code checks both axes through distance seven. All base sites are within five steps of the origin, so longer extensions cause no new contacts.

The counter takes the lexicographically first remaining vertex $i$ in a vertex set $S$ and adds the counts on $S-\{i\}$ and $S-(\{i\}\cup N(i))$. It caches each result by its remaining vertex mask. This produces the partition counts below, where $+$ labels the smaller region.

| Region | Original count | Count after deleting $3Y$ |
|---|---:|---:|
| $+$ | 2,625,147,896 | 1,731,527,276 |
| $-$ | 337,658,186,564,605,785,596 | 172,636,067,843,987,936,600 |

The same two counts for any base event used here are the constant and linear terms in detached ray odds $\xi$ at $4Y$. Only $3Y$ can be blocked there. For partition functions $Z_\pm$ and unnormalized potential sums $N_\pm$, the code multiplies the laws by $230Z_--N_-$ and $N_+-230Z_+$ before normalization. Both have positive coefficients. The averaged potential is identically 230 and
$$
 0.24585368<C<0.24585382.
$$
The code compares coefficients after clearing denominators. For a positive denominator polynomial with all coefficients positive, the ratio at any $\xi\ge0$ is between the smallest and largest individual coefficient ratios. Every decimal threshold is checked as a rational. This proves uniform bounds for all finite ray lengths and their limit. The detached path odds converge by the iteration $t\mapsto1/(1+t)$ starting at zero, whose second iterate contracts on $[0,1]$.

All 45 original pins give odds in $(1/2,32/33)$ at $(-2,-1,0)$, with its single visible neighbor vacant. The [deeper query](../mixture.md#a-three-site-exclusion-one-shell-farther-out) gives odds in $(0.9755,0.9757)$, also recovered from single and pair moments. The general interval argument survives all common pins within the two-ball and beyond. For a query within the two-ball, both regions have exactly the same neighbors. A common feasible pin pattern leaves the same free neighbors at the query in every contributing component. The odds average with weights proportional to the vacant masses.

All added vertices have odd source parity. In staggered bits, with odd-site occupation increasing, the factor for the mixture on the larger graph is a positive constant plus a positive multiple of the indicator that every added bit is zero. This factor is log-supermodular. If one configuration has all those bits zero, their meet does too. If neither does, the factor cannot decrease from its minimum. Each edge forbids one out-of-order bit pair and gives a log-supermodular factor as well. Thus the mixture and each individual graph are associated after feasible pins by the [conditional association argument](../../turn2.md#association-including-after-pins). The contradiction above uses common physical degrees in addition to that property.

## Independent check of the tangent bound

The [tangent certificate](../README.md#linear-certificates-for-a-nonlinear-objective) also admits slightly smaller bounds using the same [eleven rational rows](../tables.txt).

| Hypothesis | Strict upper bound on $C$ |
|---|---:|
| $V\ge-4000$ | 0.24667751 |
| $V\ge0$ | 0.246485353 |
| $V\ge0$ and all four neighbors of $+Y$ in the shell are present | 0.246324125 |

Use the destination frame and notation of that certificate. The tangent remainder is a tridiagonal form with diagonal $w_i$ and off-diagonal $-w_i/2$ between $i$ and $i+1$. Dividing the elimination pivot at $i$ by $w_i$ gives a recurrence with the preceding ratio $w_{i-1}/w_i=(y_i/y_{i-1})/q_i$. The bound $y_i/y_{i-1}\le32/33$ yields the stated positive pivot tests. [tangent.py](tangent.py) checks them and computes, for every row, the smallest nonnegative correction $\eta$ for which
$$
 E_0(L(y)+\eta)-\kappa N/10^6\ge0
$$
on every conditional graph.

The program fixes the **occupied second shell** $M\subseteq D\cup F$. If $B$ is the mask of unblocked first neighbors, then $E_i=2^{|B\cap\{i,\ldots,4\}|}$ in this contribution. There is one additional configuration with occupied center. Each unblocked first neighbor occurs in half the vacant-center configurations. This yields the tangent score before accounting for the third shell. Accumulate it by the mask $U$ of unblocked third-shell sites. For a retained mask $T$, the multiplicity is $2^{|U\cap T|}$. Applying the two-by-two matrix
$$
 \begin{pmatrix}1&1\\1&2\end{pmatrix}
$$
independently on each bit computes all these sums. This calculation uses exact common denominators. To carry both an integer score $A$ and $E_0$ through the same additions, it stores $2^{40}A+E_0$. There are fewer than 40 noncentral sites, so the final count is strictly below $2^{40}$ and the two integers separate exactly even for a negative score.

All 10,747,904 conditional graphs give $\eta<1.82\cdot10^{-8}$, well inside the original allowance. The corrected linear comparison passes to arbitrary averages with fixed $D$. The global tangent bound gives
$$
 C\le c+\eta p-\kappa y_5 V/10^6 .
$$
Set $q=y_5^{1/5}$. For $V\ge0$ split at $q=0.81$, and for $V\ge-4000$ split at $q=0.80162$. Above the split, $5q^5(1-q)/(1+q^5)$ bounds $C$ by AM–GM and decreases since $5-6q-q^6<0$. Below the split, $p<0.26$ and $y_5$ is bounded by the fifth power of the split point. The program uses each row's exact correction to check the table. For $|D|\le1$ the last child has probability $a\ge1/3$, and the original bound $C<0.244$ follows from $(1-a)((4+a-0.244)/5)^5<0.244$ by monotonicity.

## Replay

From this directory run the following commands with Python 3.11 or later. They use only the standard library. The [output](verified.log) rounds numbers for display.

```sh
python3 -B verify.py
python3 -B tangent.py
```

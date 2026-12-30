# Comparing all competing square routes at once

At unit activity consider a [joint critical limit](../../../joint/flow.md) of normalized staggered responses. Write $a_i$ for the signed action at child $i$ in the prescribed order and $F_{ix}$ for the mass of the path through $i$ to $x$. The [continued square event](../README.md) has conditional probability $z$ given the full current state. This includes both step choices.

**Theorem.** At a four-child source, for each $i$ with at most three exits,
$$
1-a_i\ \ge\ \frac3{46}\sum_x F_{ix},
\qquad
1-\max_i a_i\ \ge\ \frac3{49} z. \tag{1}
$$
The sum uses all exits of $i$ shared with another child. The second assertion holds at every source, with $z=0$ outside the event's source class. The proof compares whole blocks of siblings. An intervening choice can carry the response even if a later arm has zero mass, as in the [remote-site example](../response.md#why-the-interval-of-competitors-matters).

In the signed stationary equality construction, let $z_*$ be the conditional probability of the [more restricted event](../single.md). By the [improved frequency](../audit/README.md), Then
$$
\mathbb E\left[\mathbf 1_{\{z_*>0\}}(1-\max_i a_i)\right]
\ \ge\ \frac3{49}\mathbb E z_*\ >\ \frac1{86044}.
$$
This is a stationary average over source states. It gives no uniform lower bound on $z_*$ when positive. The comparison needs the signed critical lift constructed under failure of strong spatial mixing. We do not infer it for arbitrary unsigned stationary actions.

For [exactly two visible sites](two.md) a stronger coefficient holds, with a sharp example among local limits of responses to a remote field. No sharpness is asserted for (1).

## Reinstating siblings

Vacate the source and use the [common normalization](../response.md#conditioning-a-response) at that source. For a site $x$ on the positive sublattice write $r=p_x^J$, $g_x^J=\dot r$ and $R_x^J=g_x^J/(1-r)$ in a vacancy-deleted graph $J$. Calculations are on the full conditioned law before restriction to a component. Sites separated by deletions can be retained in these local expectations.

Take a consecutive block of siblings with total action $A$. Call the graphs just before and after deleting that block $H$ and $J$. In $J$ let $N_k$ denote the sites adjacent to removed sibling $k$ other than the source. For a subset $S$ of the block put $N(S)=\bigcup_{k\in S}N_k$. Define
$$
W=\sum_S \mathbf 1_{\{N(S)\text{ vacant}\}},\qquad
\lambda_S=P_J(N(S)\text{ vacant}).
$$
The siblings are pairwise nonadjacent. For fixed remaining spins $W$ counts their possible configurations. Thus $P_H(\text{block vacant})=1/\mathbb E_J W$, and
$$
A=-\frac{d}{d\epsilon}\log\mathbb E_J W.
$$
Under a finite staggered field the summand for $S$ carries the extra product of activities of $S$. At the evaluation point it is one, and its derivative is nonpositive. The extra derivatives vanish in the all-site critical limit. All lower bounds below also allow those finite terms.

Select any $m\le3$ members $k$ of the block and for each a site $x_k\in N_k$. Put $r_k=p_{x_k}^J$. For $k\in S$, conditioning first on $x_k$ vacant gives
$$
-\dot\lambda_S\ge \lambda_S R_{x_k}^J.
$$
Indeed the remaining vacancy event on the positive sublattice has nonpositive derivative after that pin. The same holds after an occupied pin by deleting its neighbors. These signs and the association used below follow from the [finite conditional covariance argument](../../../joint/flow.md#compactness-of-local-responses). All comparisons use fixed local events and pass to joint critical limits by the positive bounds on conditional probabilities.

Draw $S$ with weights $\lambda_S$. Then $A\ge\mathbb E\max_{k\in S}R_{x_k}^J$, taking the maximum over selected members only and using zero for an empty set. Conditional on all other inclusions, the odds of including $k$ are at least $P_J(N_k\text{ vacant})$, by association of vacancy events on the positive sublattice. Choose numbers $c_k$ such that
$$
\frac{c_k}{1-c_k}\le P_J(N_k\text{ vacant}).
$$
Sequential sampling with independent uniforms couples the selected inclusions above independent Bernoulli trials of probabilities $c_k$. The full conditional bounds hold for partial histories by averaging. In a uniform random order take the first successful trial. Given success of $k$, the chance that some other success precedes it is at most $\tfrac12\sum_{l\ne k}c_l$ by the union bound. Hence
$$
A\ge\sum_k\left(1-\tfrac12\sum_{l\ne k}c_l\right)c_k R_{x_k}^J. \tag{2}
$$
We can also use $A\ge c_k R_{x_k}^J$ individually.

## Siblings earlier than the chosen arm

For clarity, here is the prefix comparison used for both blocks. In the graph $G$ just after deleting $i$, let $u_j$ be the probability the first $j$ exits of $i$ are vacant, $u_0=1$, and let $d$ be the exit count. The occupation probability at $i$ just before deletion is $p=u_d/(1+u_d)$. If $x$ is in position $j$ after prefix $B$ at $i$, then
$$
F_{ix}=pR_x^{G-B},\qquad
g_x^G\ge u_{j-1} g_x^{G-B}=\frac{u_j}{p}F_{ix}\ge\frac{F_{ix}}{1-p}.
$$
The first identity follows from cancellation of the intermediate response normalization. The inequality keeps the within-vacancy covariance term at each successive pin, as proved in [the conditional response comparison](../response.md#conditioning-a-response).

Take all earlier siblings as the block. Select those sharing an exit $x$ with $i$. Each shares at most one, and their shared sites are distinct. The graph $J$ is the one just before taking $i$. For one selected $k$ abbreviate $r=p_x^J$. With $G=J-i$ and $p=p_i^J$, differentiate $r=(1-p)p_x^G$ using $a_i=-\dot p/(1-p)$. This gives
$$
g_x^J=(1-p)g_x^G+r a_i\ge F_{ix}+r a_i. \tag{3}
$$

We use a cubic geometry restriction on the simultaneous smallness of $r$ and the probability that the remaining exits of $k$ are vacant. Put
$$
h=16P_J(N_k\setminus\{x\}\text{ vacant}\mid x=0),\qquad
b=32r/(1-r).
$$
We have $h,b\ge1$ by the vacancy bounds, since $k$ has at most five exits and $x$ has at most five neighbors left. In fact
$$
h\ge 9/8\quad\text{or}\quad r\ge1/8. \tag{4}
$$
If $k$ has at most four exits then $h\ge2$. Otherwise use $i,k$ also for their unit vectors and choose a perpendicular third axis $e$. For $u\in\{k,e,-e\}$ the sites $y=k+u$ are all present, and each is adjacent to its partner $t=x+u$ if present. In $J$ conditional on $x$ vacant let $U,V$ be the vacancy probabilities at one pair, with $V=1$ for a missing $t$. Then $2U+V\ge2$ and $U+2V\ge2$, by conditioning each site on its neighbor vacant. Thus $UV\ge4/9$ (minimize on the two lower boundary segments).

By association $h\ge\prod 2U$, using the fourth vacancy factor at least $1/2$. The odds at $x$ equal the probability all its remaining neighbors are vacant conditional on $x$ vacant. Association on the opposite sublattice therefore gives $b\ge\prod 2V$, using two further slots. Consequently $hb\ge(16/9)^3>(9/8)(32/7)$, proving (4).

Use $h'=\min(h,9/8)$ and $c_k=(1-r)/(16/h'+1-r)$, allowed in (2). Then $c_k\le1/15$. By (3),
$$
c_k R_x^J\ge
\frac{(1+r)F_{ix}+r(a_i-F_{ix})}{16/h'+1-r}
\ge \frac{F_{ix}}{15}+\frac{a_i-F_{ix}}{560}.
$$
The first coefficient uses (4) and $r\ge1/33$. The second uses $h'\ge1$ and $r\ge1/33$. Since $a_i\ge\sum_x F_{ix}$, the earlier block covers its shared routes with coefficient at least
$$
\left(1-\frac{m-1}{30}\right)
\left(\frac1{15}+\frac{m-1}{560}\right)>\frac3{46}
\quad (1\le m\le3).
$$

## Siblings later than the chosen arm

Now use all later siblings as the block and select those sharing an exit with $i$. Here $H$ is the graph just after deleting $i$, and $J$ has all siblings removed. For a selected $k$ write $q=p_x^H$, $r=p_x^J$ and $M=\sum_x q$ over selected sites.

Only $k$ in the block touches $x$. Conditional on $x$ occupied, $W$ reduces to the multiplier for the block without $k$. Conditional on $x$ vacant it has the extra factor $1+\mathbf 1_{\{N_k\setminus\{x\}\text{ vacant}\}}$. By association the expectation of the reduced multiplier can only increase on switching to $x$ vacant. Under this pin the two factors are positively associated, and the extra factor has mean at least $17/16$. Thus
$$
q=r\frac{\mathbb E_J(W\mid x=1)}{\mathbb E_J W}
\le\frac{16r}{17-r}\le\frac{16}{33},\qquad
g_x^H\le\frac{16}{17-r}g_x^J+qA. \tag{5}
$$
The derivative bound uses the nonpositive derivative of the conditional numerator multiplier.

Take $c_k=(1-r)/(17-r)$, so $c_k R_x^J=g_x^J/(17-r)$ and $c_k\le(1-q)/16$. The individual bound gives $g_x^H\le(16+q)A\le(544/33)A$. In (2) each parenthesis is at least $(59/2+M)/32$, since the sum of the other $1-q$ terms is at most $2-M+1/2$. Therefore
$$
\sum_x g_x^H\le\left(\frac{512}{59/2+M}+M\right)A\le18A.
$$
The factor increases up to $M=16/11$, where it is $134800/7491<18$.

Let $u_j$ be the probability in $H$ that the first $j$ exits of $i$ are vacant, $u_0=1$, $d\le3$ the exit count, $w=u_d/u_{d-1}$. If any selected exit exists then $1/2\le w\le1$. For the exit in position $j$, [the prefix bound](../response.md#the-common-conditional-graph) gives
$$
F_{ix}\le \frac{u_d/u_j}{1+u_d}g_x^H.
$$
The numerator factor is at most $w$ except at the last exit, and $u_d\ge w/4$. Using both bounds on $g$ gives
$$
\sum_x F_{ix}\le \frac{18w+(544/33)(1-w)}{1+w/4}A
\le\frac{4552}{297}A<\frac{46}{3}A.
$$
Here the fraction decreases from $w=1/2$. Adding the two block comparisons proves the first part of (1). For a largest branch $i$, the event mass on the other branches is at most $1-a_i$. If $i$ is ineligible it contributes zero itself. This proves the second part.

## Checks

Run `python3 -IB check.py` in this directory. The [exact finite tests](check.py) use staggered responses and individual perturbed sites, varying the parent order and the exit order independently. The script also checks the rational constants and the [two-site example](two.md). See the [recorded output](verified.log).

# The two small cores cannot supply the forced square events

The [continued-square minimum](geometry/square.md) is attained locally by two routes entering a common exterior. It is natural to ask if occurrences arbitrarily close to that minimum can supply all the [required square events](README.md). The following excludes a whole interval.

Use any stationary lift carrying [ordinary occupations](../../joint/README.md#carrying-the-common-exterior), with the conditional action resampled given the state. Let $E_-$ be the event $E$ from the [walk theorem](README.md) with the extra restriction
$$
V(v)\le-184320.
$$
Let $S$ consist of all four-child sources with nonzero incoming symbol and $V(v)>-184320$. Split $S$ into the two cases $S_z,S_t$ below. With $\sigma$ the score, we have
$$
\sigma-\Pr(E_-)\log40+\Pr(S_z)\log3+\Pr(S_t)\log5\le\log(0.9994).
\tag{1}
$$
In particular **$\Pr(E_-)>1/6147$ at zero score**. The same frequency is required after exempting both of the small cores entirely. A rise of at least 184320 on a shared square is therefore compulsory. For the signed optimizer the [bound on competing response](response.md) continues to hold with $z$ there replaced by the conditional probability of $E_-$.

## Classifying the high end of the source potential

Use source coordinates with $v=0$. Put
$$
y=-Y,\quad b=Z-Y,\quad z=-2Y,\quad t=Z-2Y,\quad A=\{Z-X,b,2Z,Y+Z\}.
$$
The [exterior comparisons](geometry/square.md#why-the-first-sharp-example-fails) through the three cost tests use only $V(v)>-184320$ and the source geometry. They force incoming symbol 3, missing exit $Y$, and visible shell $A$ or $A\cup\{z\}$. The only possible exterior neighbor of $A$ is $t$, and $z,t$ cannot both be present. In an infinite continuation at least one is present. The finite geometry needed for these conclusions holds almost surely by stationarity, since one can start a fixed number of steps earlier. A sampled path has infinite continuation almost surely.

* $S_z$ has $z$ present. Every continuing path first reaches $z$ via $0,y,z$ or $0,Z,b,y,z$. After deleting $y$ both routes leave the same component at $z$. The [two-route count](geometry/sharp.md#the-two-paths) applies unchanged, with the relaxed odds bound $s<7614/59071$ from $V(v)>-184320$.
* $S_t$ has $t$ present. The paths to $t$ are $0,y,b,t$ and $0,Z,b,t$. The [square count](geometry/square.md#the-two-branches) applies with $s<7614/118210$.

Here $s$ is the odds of the indicated entrance in the exterior component. Sum over the two paths the products of true occupations at strict ancestors of the entrance. The preceding formulas give

| Case | Path lengths | Source $p$ | Sum of path products |
|---|---|---|---|
| $S_z$ | 2, 4 | $4(1+s)/(30+21s)$ | $36(1+s)/[(30+21s)(26+17s)]\le3/65$ |
| $S_t$ | 3, 3 | $(2+s)/(15+10s)$ | $(1+s)/[(3+2s)(13+9s)]\le1/39$ |

Both have $0.13\le-\log(1-p)\le0.15$. For the lower bound use $p\ge0.13$. For the upper bound use $(1-p)(1+0.15+0.15^2/2)>1$ at the two endpoints of each range of $s$, using monotonicity of the fractions.

## Replacing the single steps

Let $Q=0.9994$. Use the **same** positive heights as in the [marked walk calculation](README.md#the-marked-path-inequality). The final integer sweep also verifies the following.

* Every height is at most $0.65$ by its horizontal line.
* Every class with incoming symbol 3 and legal exits containing $0,2,3,4$ has height at least $0.1$ on $[0.13,0.15]$, for every flag. The checker tests every line at both endpoints on all 22,430 such rows.

At a visit to $S$ stop at the entrance $z$ or $t$, using only the two continuing paths. Denote the height at the start by $U$, the terminal heights by $U_\pi$, and the strict-ancestor products by $w_\pi$. Assign the whole path factor $c=3$ or $5$ respectively. For both cases
$$
\sum_\pi c Q^{-|\pi|}w_\pi U_\pi
\le Q^{-4}\cdot0.65 \max\{3\cdot3/65,5/39\}<0.1\le U.
\tag{2}
$$
This allows the two arrival labels to differ and uses no assumption about the split between the two paths.

No other visit to $S$ is skipped before that stopping time. The only intermediate vertex with four children can be $Z$, with three leaves, whereas a source in $S$ has two non-leaf children. A pair beginning one step before the block cannot be in $E_-$, because the destination has degree four. A pair beginning at the start is exempt. The only subsequent possible source before the entrance is $Z$. Its step through $b$ continues to $y$ or $t$, neither of which touches a second child of $Z$. Thus no occurrence of $E_-$ is lost. The terminal vertex is processed in the following block.

For a length-$n$ stationary path choose a compatible set of walk labels on the full prefix, including the required descendants. Use (2) at $S$ whenever at least four steps remain. Otherwise use a single step and the [walk inequality](README.md#the-marked-path-inequality), divided by $Q$. Outside the final three steps, single steps count the required pairs when leaving their destination. In the last three steps at most three extra penalties and at most three omitted rewards cost a fixed multiplicative factor. This also covers paths ending within one of the displayed cores.

Iterating these inequalities over the supported paths bounds the sum of strict-ancestor weights multiplied by $40^{-\#E_-}3^{\#S_z}5^{\#S_t}$ by $C Q^n$ for a fixed height and end-effect constant $C$. The exponents count the $n-1$ consecutive pairs and the $n$ strict ancestors, respectively. Incompatible finite continuations have zero probability and need not be included. Apply log-sum to the stationary path distribution given its initial state, use the entropy chain rule and divide by $n$. The conditional mean kernel preserves the one-step law and can only increase the score. Taking the limit gives (1).

The frequency estimate uses an ordinary stationary lift and its actual transitions. The argument does not assert that marks assigned by averaging different exterior laws satisfy the physical core classification.

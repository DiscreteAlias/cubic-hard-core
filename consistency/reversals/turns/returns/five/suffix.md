# A four-symbol bound on uninterrupted runs

At unit activity the [run inequality](README.md) holds on every full **nonroot** occurrence with factor **0.79836** in a weight using at most four recent symbols. More precisely, write $h$ for that word and $p_s$ for the actual occupation. There are rational $2/5<w_h<2$ and rational points $y_h$ such that, for $H_s=w_h\sqrt{p_s}$,
$$
 p_s\sum_{i:\ d_i=5}H_i\le 0.79836\,e^{-D_s}H_s,\qquad
 D_s=\frac{\|x-y_h\|^2}{2\sqrt{66}}+
       \frac1{48}\sum_{i\notin A_h}(p_i-\ell_i),\qquad
 x_i=\sqrt{p_i}.
$$
The sum of $e^{\sum D_s}\prod p_s$ times terminal height over all uninterrupted runs of $m$ edges is at most $0.79836^m$ times initial height. The factors in both products use strict ancestors. No entry or exit cost is included.

## Short histories

The initial word at a child of the graph root is the single symbol 0. Append the symbol of each edge, retaining at most the last four. Start the geometry at the oldest recorded occurrence in its own frame, with incoming symbol given by the first letter. Remove its predecessor at $-X$. Take each subsequent step in the word, deleting its source and all earlier arms in order. Use a full lattice ball of radius five about the oldest occurrence before these deletions. There are at most three steps in the word after its first letter and at most two additional steps to inspect. Thus the outer cutoff removes no required site.

This construction enlarges the actual remaining graph in the inspected neighborhood. An earlier arm was already absent or is deleted on that step. Consequently every actual word ending at a full source passes the construction with all five arms present. The surviving word counts at lengths one through four are $1,5,13,325$. For each word, $A_h$ consists of the arms with five exits in this enlarged graph. A full child must lie in $A_h$, and its updated word has a checked row.

Delete the source. For an ordered arm $i$ let $\ell_i$ be its occupation with earlier arms deleted and all available second-shell sites unblocked. By the [common exterior comparison](README.md#all-five-arms-see-one-exterior), $p_i\ge\ell_i$. To compute these lower endpoints, count subsets of the second shell by the mask $a$ of arms that they block. Begin with the empty mask at count one. A shell site incident to arms $b$ sends a copy of the count at $a$ to $a\cup b$ and keeps a copy at $a$. For a prefix of deleted arms $J$, weight the resulting counts by $2^{5-|a\cup J|}$. Then $\ell_i$ is half the weighted fraction with $i\notin a$. In particular $\ell_i\ge1/17$ on the omitted arms since they have at most four exits.

## Integer verification

Let $b_i$ be the updated weight for $i\in A_h$ and zero otherwise, $R=0.79836$ and $M(x)=\sqrt{1+1/\prod_i(1-x_i^2)}$. The actual odds equation gives $M(x)=1/\sqrt{p_s}$. At $y=y_h$ set $m=M(y)^2$. The verifier checks the strict positivity of
$$
 Rw_h\left(m+(m-1)\sum_i\frac{y_i(x_i-y_i)}{1-y_i^2}\right)
   -\sqrt m\sum_i b_ix_i
$$
on the box $\sqrt{\ell_i}\le x_i\le1/\sqrt2$. This is the tangent comparison multiplied by $M(y)$. The first term is rational at rational endpoints. Enlarge the box and round $\sqrt m$ upward by integer square roots at scale $10^{11}$. Minimize the linear terms separately at the two enlarged endpoints of each interval. The 24 passes selecting weights and points use integer arithmetic and need no convergence hypothesis.

For $i\notin A_h$ the linear minimum occurs at the lower endpoint. After dividing by $M(y)$, retain the gain $\partial_i M(y)(x_i-\sqrt{\ell_i})$. The check gives $y_i>0.24$ there, so $\partial_i M(y)>0.24/\sqrt2$. Also $x_i-\sqrt{\ell_i}\ge(p_i-\ell_i)/\sqrt2$. Since $M(x)\le\sqrt{33}$ and $0.24/(2\sqrt{33})>1/48$, this yields the linear term in $D_s$. The [Hessian bound](../tangent/README.md) gives the quadratic term. Finally $1-D_s\le e^{-D_s}$.

## Independent checks of the two-symbol tests

The same [program](suffix.py) reconstructs the 25-case comparison at 0.817765 and the 50-case tilted comparison at 1.35465. It uses the signed-axis geometry of [the rectangular box check](square.py), sums over shell subsets and checks the rescaled tangent without importing the earlier weights or proposals. In the two-symbol calculation a graph-root child can use $00$. The extra fictitious predecessor is then at $-2X$ relative to that child and cannot be reached through any present arm in two steps.

Run `python3 -IB suffix.py` with Python 3.11 or later. Compare with [the recorded margins](suffix.log). The minimum in each row of the log is taken after multiplication by $M(y)$.

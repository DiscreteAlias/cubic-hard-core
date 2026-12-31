# Compulsory short runs and a first-return test at pairs

An [independent check](flags.md) verifies the finite records and gives sufficient 500-step tests that allow changing the height.

Use the [five pressure inequalities](pressure.md) on the physical recursion at activity one. A full vertex has five actual children. A run is maximal. Define $B_K$ to be a run of two through $K$ full vertices, inclusive, whose second vertex has occupation in $[0.032,0.418]$. Require a nonfull vertex immediately on each side.

**Theorem.** Any stationary law of score zero would have the following frequencies of starts of $B_K$, per step. The run can equally be counted on its first subsequent nonfull vertex because it has bounded length. The rows are nested.

| $K$ | Frequency greater than | Penalty $\delta$ | Rate $Q$ | $\theta$ |
|---:|---:|---:|---:|---:|
| 5 | $1/2800$ | 0.709179 | 0.9998771 | $323/324$ |
| 6 | $1/166$ | 0.723756 | 0.9980472 | $601/801$ |
| 7 | $1/102$ | 0.732701 | 0.9969446 | $80/133$ |
| 8 | $1/80$ | 0.738729 | 0.9962079 | $126/251$ |

Each row also certifies exponential contraction of the total path mass **avoiding the completed pattern**, at rate $Q$ up to a constant. This leaves paths with repeated short runs as a necessary part of any obstruction.

## Moving the charge to the end of a run

Use the two start tests of [the pressure table](pressure.md#five-pressure-inequalities) with their common count of preceding full vertices capped at two. Call their heights $H_1,H_2$ in order of appearance. Define $H=H_1^{1-\theta}H_2^\theta$. By Hölder on the actual children,
$$
 M p_s \sum_i H_i^{\rm child}\le Q H_s,\qquad
 M=M_1^{1-\theta}M_2^\theta,\qquad
 0.9925^{1-\theta}0.9999^\theta\le Q ,
$$
where $M_1,M_2$ are the original multipliers and the sum uses the geometric mean at each child.

Put $m=K-1$, $b=1.09$ and $L=b^{-m\theta}$. At a start in the wider interval the combined multiplier is at least
$$
 0.77^{1-\theta}0.709^\theta\ \ge\ L\ \ge\ \delta.
$$
This holds outside the narrower interval too, since there the first factor uses one. At each additional full vertex it is at least $b^\theta$. It is at least one elsewhere.

Keep a factor $F$ before processing each vertex, initially one. At a start in the wider interval send $F'=L$ to the children. On each continuation send $F'=\min(1,b^\theta F)$. At all other steps send one. A nonfull vertex with $F<1$ therefore recognizes exactly $B_K$. Its run had at most $m-1$ further full vertices after the first pair. Charge $\delta$ on the step out of that nonfull vertex, and one on every other step. For this new multiplier $D$ the cases give $DF'\le MF$. Consequently
$$
 D p_s\sum_i h_i\le Qh_s,\qquad h=FH. \tag{1}
$$
The heights are bounded uniformly above and away from zero. The rule uses only a finite run record and the ordered occupations. At an initial occurrence one can use a fresh count, which affects a bounded prefix compared with a stationary past.

Iteration gives the assertion about avoiding completions. On a stationary path the log-sum inequality gives $\sigma+\Pr(B_K)\log\delta\le\log Q$. Equivalently apply it to (1) directly with the finite past in stationarity. For a direct limit argument iterate the uniform path sum estimate on finite physical trees with a fresh record. At fixed depth the degrees stabilize. A run in the closed occupation interval receives a discount, so the limiting product is at most the lower limit of products. This passes the bound to the stationary space without identifying the memory-ten row from its shorter labels. At most the initial run can have a different charge from a stationary past. Apply path entropy as in the pressure proof and divide by the length. The frequency column follows from $Q^n<\delta$ for its displayed denominator $n$.

## A second stopping rule with a larger frequency

Use just the first pair test of [the pressure table](pressure.md#five-pressure-inequalities). Mark a full occurrence reached from a full parent with current occupation in $[0.115,0.335]$. Charge the mark on the step **out** of that occurrence. Use $D=0.89$ there, one elsewhere, with the original height for this test. Dropping its nonnegative occupation charge proves (1) with $\delta=0.89$ and $Q=0.9925$. This event allows overlapping pairs. The count of preceding full vertices must pass through a completion, so the next step can complete again.

## Discounted sums and sufficient tests

Take finite physical occurrences with the appropriate incoming record, including their descendants. Use the [first-completion operator](../README.md#the-first-completion-operator) for the chosen mark. Start the search with no event already counted at the current occurrence. A return ends on the child reached by the charged step. Write $R_k$ for the sum at length $k$ with plain path masses, the product of source occupations through that step. Use inherited records at both ends. In the bounded-run test a completion sends fresh records, so start that test fresh, as immediately after a nonfull vertex. For arbitrary pasts the initial wait up to the first reset has the same uniform bound by (1), but a pending run can charge on the very first edge. The minimum length three below is for fresh starts only.

Each first completion has exactly one charge and the paths are prefix-free. Normalize each edge by its factor $Dp_s h_i/(Qh_s)$, whose sum is at most one. Thus
$$
 \sum_{k\ge j}Q^{-k}R_k h\le\delta^{-1} h,\qquad
 \sum_{k>n}R_k h\le Q^{n+1}\delta^{-1}h . \tag{2}
$$
Here $j=1$ for the pair and $j=3$ for bounded runs since two full vertices and then the first nonfull vertex must take a step. For both events strong spatial mixing is equivalent to uniform contraction of some power of $R=\sum R_k$ on bounded functions in the supremum norm. Indeed paths with no completion to length $n$ cost at most a constant times $Q^n$ by (1). The [decomposition by successive completions](../README.md#why-this-suffices-for-mixing) now gives the forward response bound from contraction. Conversely each $l$-fold return has length at least $jl$, so exponential decay of the plain level sums bounds its norm by a vanishing tail.

There is a useful allowance for changing heights. Take $h\le g\le A h$ after a constant rescaling. If $y=R_{\le n}g/g$ at a start, it spends at least $Q^{-j}y$ of a discounted budget of $A/\delta$. Hence
$$
 \frac{Rg}{g}\le (1-Q^{n+1-j})y+A Q^{n+1}/\delta .
$$

**Sufficient inequalities.** In any one row, a uniform upper bound on $y$ as displayed would imply strong spatial mixing at one. Each row uses its own event and height. The tail column is the proved estimate in the original height $h$.

| Event | $A$ | $n$ | Sufficient $y$ | Tail in $h$ below |
|---|---:|---:|---:|---:|
| Pair | 1 | 500 | 0.9972 | 0.026 |
| Pair | 1 | 800 | 0.9997 | 0.0028 |
| Pair | 2 | 800 | 0.9970 | 0.0028 |
| $B_8$ | 1 | 1,000 | 0.9921 | 0.0302 |

For example the first inequality would give $Rg/g<0.99993542$. The [immediate-return construction](failure/README.md) disproves both pair rows with $A=1$, already at one step. The pair row with $A=2$ and the bounded-run test remain open. [New weights](adjusted/README.md) reach the 0.9970 target through nine and give another sufficient test through 500. The earlier 29-step certificate stops at a different event and cannot be substituted here. A failed fit in any of the displayed heights would still leave open the general power criterion.

Run `python3 -IB windows.py` after the [pressure replay](pressure.md#replay). The [rational test](windows.py) raises the Hölder comparisons to integer powers and checks the [rates and thresholds](windows.log).

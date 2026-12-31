# A check of the run record and a cut after 500 steps

This verifies the [bounded-run and stopping argument](windows.md) at activity one. The [independent check](flags.py) tracks the true length capped at $K+1$, the wider start condition and the numerical record. It visits every state reachable from a fresh start. At a full step it allows occupations inside both intervals, inside just the wider one, or outside both. A nonfull step resets the record. It checks both the exact completion indicator and the local multiplier inequality after raising to the denominator of $\theta$.

## Direct stationary comparison

Let $E$ be the frequency of starts in the wider interval and $C$ the continuation frequency. By the [pressure inequalities](pressure.md),
$$
 E\ge \frac{\log(0.9925)}{\log(0.77)},\qquad
 C\log(1.09)\le\log(0.9999)-E\log(0.709).
$$
The first comparison uses the narrower interval. If $f_K$ is the frequency of $B_K$, every other wider start is followed by at least $m=K-1$ continuations. These contributions are disjoint. Hence
$$
 f_K\ge E-\frac C m\ge
 E+\frac{E\log(0.709)-\log(0.9999)}{m\log(1.09)}.
$$
The last expression increases in $E$ since $0.709\cdot1.09^m>1$. The [log](flags.log) reports the resulting bounds as integer billionths, including $f_6>0.006047040$. The logarithm series uses $z=(x-1)/(x+1)$, reciprocal reduction to $x\ge1$, and the odd terms through degree 29 of $2\operatorname{atanh}z$, with remainder bounded by $2z^{31}/(31(1-z^2))$.

## Using the unfinished paths

For the pair rule let $U$ be the ordinary one-step operator at unmarked sources, zero at marked ones. Use the original pair height $h$, $Q=0.9925$, $\delta=0.89$ and $h\le g\le A h$. Start with **any inherited record**, including the records on reaching the cut. This is a stronger domain requirement than testing only states immediately after a completion.

Put $y=R_{\le n}g/g$ at the current state. The first completions by step $n$ and the unfinished prefixes of length $n$ together form a prefix-free set. Normalizing by the original pair inequality gives
$$
 \frac{U^n g}{g}
 \le A Q^n-\delta Q^{n-1}y.
$$
Indeed the completed part costs at least $\delta Q^{-1}R_{\le n}h$ in the discounted budget, and $g\le Ah$ works for both sets of terminals.

Suppose $y\le a$ uniformly. Let $c=AQ^n-\delta Q^{n-1}a$ and $\eta=a/(1-c)$. When $0\le c<1$ and $\eta<1$, use
$$
 Rg=R_{\le n}g+U^n Rg
$$
and induction downward from the leaves. The new bound in units of $g$ is
$$
 y+\eta(AQ^n-\delta Q^{n-1}y)\le a+\eta c=\eta.
$$
This holds uniformly over finite physical trees and proves mixing by the [return criterion](windows.md#discounted-sums-and-sufficient-tests).

| $n$ | $A$ | Sufficient upper bound $a$ | Full factor below |
|---:|---:|---:|---:|
| 500 | 1.2 | 0.99281 | 0.999991683 |
| 500 | 2 | 0.97387 | 0.999995609 |
| 800 | 2 | 0.99732 | 0.999999420 |

These are sufficient tests. The indicated finite inequalities remain open. The [fixed-height counterexamples](failure/README.md) show why some variation of the height is needed. Run `python3 -IB flags.py` to reproduce the record and rational checks.

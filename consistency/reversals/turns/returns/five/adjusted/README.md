# Adjusting the height at repeated pair completions

The [direct check](audit/README.md) verifies all five heights, improves the marked-step costs and [tightens the joint pattern estimates](audit/README.md#combining-the-two-audits).

Use the [pair rule](../windows.md#a-second-stopping-rule-with-a-larger-frequency) at unit activity. A marked source has five actual children, follows another such vertex and has occupation in $[0.115,0.335]$. Complete on the step out of the marked source. Carry the previous-full flag across this edge, so two completions can be consecutive. Let $R_l$ sum over first completions in exactly $l$ steps, multiplying by the occupations of all strict ancestors. Put $J=R_1$ and $R=\sum_{l\ge1}R_l$. Write $h$ for the first [pressure height](../pressure.md), which fails the [fixed-height test](../failure/README.md) at one step.

**Theorem.** For each row separately there is a positive height $g$ with
$$
 h\le g\le A h,\qquad R_{\le k}g\le\eta g,\qquad Jg\le\eta D h .
 \tag{1}
$$
All starting flags are allowed. All bounds are uniform over physical nonroot occurrences with the prescribed walk row. Each row uses its own terminal height throughout the sum. The last column prices the final step relative to the *old* height, which reduces the cost of the tail.

| $k$ | $\eta$ | $A$ | $D$ |
|---:|---:|---:|---:|
| [1](h1.log) | 0.9400 | 1.947889 | 1.947879 |
| [6](h6.log) | 0.9738 | 1.962473 | 1.616772 |
| [7](h7.log) | 0.9738 | 1.978519 | 1.620430 |
| [8](h8.log) | 0.9875 | 1.768515 | 1.513895 |
| [9](h9.log) | 0.9970 | 1.685933 | 1.462754 |

These are bounds on cumulative first returns. They do not address the same operators as [complete runs between nonfull vertices](../crossings.md). An [unrestricted upper bound](../budget.md) covers the whole 500-step sum at factor $25/24$ in another height. It exceeds one. A second consequence of (1) is a [joint condition on isolated vertices, intermediate gaps and short runs](patterns.md).

## A sufficient test and a compulsory range of gaps

Let $Q=0.9925$. At an unmarked source $p_s\sum_i h_i\le Qh_s$. Stop just **before** the first marked source and use $Jg\le\eta D h$ there. Stopping prefixes are disjoint and each unmarked edge can be normalized by $p_s h_i/(Qh_s)$. Hence
$$
 \sum_{l\ge1}Q^{-(l-1)} R_lg \le \eta D h\le \eta D g .\tag{2}
$$
The exponent is $l-1$ because the last step uses the separate estimate. At a marked start there is only $J$. At any other start the first possible length is at least two. If $y=R_{\le m}g/g$ there, then
$$
 Rg/g\le y+Q^m(\eta D-y/Q).
 \tag{3}
$$
In particular for the seven-step weight a uniform upper bound of **0.01265** on $\sum_{l=8}^{500}R_lg/g$ would suffice for strong spatial mixing. Indeed this would give $y\le0.98645$ at $m=500$ and the right side of (3) would be strictly below one. [The extra inequality is false](../eight/README.md), already at length eight. The implication remains valid. A [joint bound](../eight/joint.md) charges part of the eighth step together with every earlier term. It suffices to check unmarked starts. The [first-return criterion](../windows.md#discounted-sums-and-sufficient-tests) then applies.

Here are other cuts, with the corresponding necessary fraction of *marked pair completions* followed by a gap in the indicated range under any stationary law of score zero. The sufficient extra bound column is a sufficient target on the sum over that range in the indicated weight. **Every displayed numerical allowance has since been disproved** by one [induced box](../eight/README.md). The necessary fractions remain valid. The small fraction concerns frequencies along a stationary path, not the uniform mass to be bounded at every starting state.

| Weight from $k$ | Gap range | Sufficient extra bound | Necessary fraction greater than | Divisor $b$ |
|---:|---:|---:|---:|---:|
| 1 | 2–89 | | $1/11$ | 1.94 |
| 6 | 7–500 | 0.01274 | $1/299$ | 42 |
| 7 | 8–450 | 0.00624 | $1/556$ | 28 |
| 7 | 8–500 | 0.01265 | $1/299$ | 41 |
| 7 | 8–700 | 0.02325 | $1/221$ | 128 |
| 8 | 9–500 | 0.00092 | $1/4098$ | 41 |
| 8 | 9–550 | 0.00461 | $1/900$ | 60 |
| 9 | 10–800 | 0.00190 | $1/3132$ | 386 |
| 9 | 10–1000 | 0.00275 | $1/2675$ | 1137 |

For the fraction bound divide just the paths of length $k+1$ through $m$ by $b$. Let $x=\max(Q^k/b,Q^m)<Q$. At an unmarked start the short sum $a=R_{\le k}g/g$ uses at least $a/Q$ of (2). The other terms after division are at most $x$ times the remaining budget. Thus the adjusted return has factor at most
$$
 r=\eta [1+(D-1/Q)x].
$$
At a marked start the factor is at most $\eta$. For $k=1$ the short sum at every unmarked start vanishes, so $r=\eta\max(1,Dx)$ suffices.

To see the frequency conclusion, multiply the mass by $1/r$ per completion and by $1/b$ per selected gap between successive completions. The initial wait to a first completion has bounded total weighted mass by (2), since $g$ is uniformly positive and bounded. Each additional full wait has operator norm at most one in $g$. An unfinished segment has uniformly bounded mass at every fixed length by the unmarked inequality. On words of length $n$ sum over at most $n+1$ choices of the number of completions, allowing any lengths of all complete waits. The remaining length is determined for each prefix. This bounds the weighted mass by a constant times $n+1$.

At zero score the conditional log-sum inequality now gives $f\log(1/r)\le f_{\rm selected}\log b$ per step. Boundary errors are bounded for fixed $m$. By [the pair test](../pressure.md) $f>0.0646$. If $br^N<1$, the fraction $f_{\rm selected}/f$ exceeds $1/N$. The [rational comparisons](rates.py) verify the two columns independently. As in [the switch proof](../isolated.md), one can lift each limiting tree to consistent memory-ten rows and apply the inequalities at the limiting occupations themselves. Uniform path bounds then remove all hidden labels.

## Verification of the finite inequalities

The [program](returns.cpp) reads the first pressure table. Its two flags for one or more preceding full vertices have identical intercepts, checked on input. Call that flag after and the other flag fresh. Use the same $B=2^{24}$, $t=-\log(1-p)$ and lines $w_j/B+jt$ for $0\le j<16$. At after states start the proposed intercepts $w$ at those of $h$. The minimum of the proposed lines is the terminal weight on after states. For the one-step test alone keep $h$ at unmarked after states, so the proposed terminal lines still dominate. At fresh states use $A h$ since a completion always sends the after flag.

For a fixed proposal build upper lines $z_{l,f}$ on $R_{\le l}g/\eta$, starting at zero for horizon zero. At each source take the coordinatewise maximum of the applicable alternatives.

1. A marked source uses all five children with the proposed terminal lines. Multiply by $p/\eta$. This same vector is retained at every horizon, even if a longer continuation would be cheaper.
2. A nonfull source sends fresh to every child. Sum up to the four largest legal intercepts for each common child slope from $z_{l-1,\rm fresh}$. This option is zero before horizon three, since a fresh child cannot mark immediately.
3. A full but unmarked source uses all five children with $z_{l-1,\rm after}$. For a fresh source all occupation cells are possible. For an after source allow only cells meeting the complement of the marking interval.

The last two alternatives multiply by $p$ alone. All parent lines are certified by the [two-endpoint tangent calculation](../../coupled/README.md#tangent-test-over-the-entire-continuum), with the actual sum $s=\sum t_i$ and cell width $1/16$. Each inner choice of child slope is valid on its entire cell. In particular neither the minimizing slope nor the maximizing subset has to be unique. A barrier separates every pair of horizons.

**Cell cuts.** Write $P(s)=1/(1+e^s)$. Cells are numbered by their left endpoints $j/16$. The rational tests check
$$
 P(10/16)>0.335>P(11/16),\qquad P(32/16)>0.115>P(33/16).
$$
Check cells 10 through 32 for marking and cells 0 through 10 and 32 through 55 for possible nonmarking at an after full source. The two edge cells are included on both sides. For nonfull sources with at most $d$ children retain $\lceil11.1d\rceil$ cells since $\log 2<0.69375$.

For a full source use the upper cap $c/1000$ from [the unblocked common shell](../pressure.md#verification-of-2), rounded up with the corrected numerator. At a right endpoint the rounded tangent value of $P^\#$ exceeds $P$ by less than 0.0002. Indeed for $v=1/32$ the difference before the exponential truncation error is bounded by
$$
 2^{-30}+\frac{e^v/(1+v)-1}{4}
 \le 2^{-30}+\frac{v^2}{8(1+v)(1-v/3)} .
$$
Use the two logistic denominators or $a/(1+a)^2\le1/4$. The grid's exponential lower sum changes this upper bound by less than $10^{-45}$ since the omitted exponential tail starts at order 61 with argument below $7/2$. Discard only leading cells whose rounded right value exceeds the cap by more than 0.0002. Monotonicity of $P$ excludes every such cell.

**Acceptance.** Lift violated after intercepts to the required values, adding 400 units after pass 12. Accept only a simultaneous pass with $z_{k,\rm after}\le w$ throughout, before any update. For ratios of lines of the same slope a factor of at least one need only be verified at a lower bound on $t$. Compare $w$ against the old after lines and $z_{k,\rm fresh}$ against the old fresh lines at $\lfloor0.03B\rfloor/B\le1/33$. This verifies both the spread and the fresh inequality. The one-step spread and the immediate comparison $z_{1,\rm after}/h$ use $\lfloor0.12B\rfloor/B$ since $-\log(1-0.115)>0.12$ on the marking band. For the one-step test $z_{1,\rm fresh}$ vanishes. The logs report ceiling ratios in millionths.

All vectors used as inputs have intercepts at most $14B$. For intermediate outputs the first intercept is largest by the nonnegative slopes and positive tangent vacancy lower bounds. The unscaled sum before division fits 32 signed bits since $(5\cdot14+15\cdot3.5)B<2^{31}$. Products use signed 64 bits. [The input check](inputs.py) verifies that the six rows with a small constant denominator have no two-edge continuation, and hence identically zero return bounds. All other ratio denominators are at least $\lfloor0.03B\rfloor$, including every positive slope, so the final rounded ratios fit signed 32 bits.

## Replay

Use [the canonical walk and pressure export](../failure/README.md#replay). From this directory run

~~~sh
bash replay.sh walk.txt prices
~~~

This runs five fits and [the scalar comparisons](rates.log), then regenerates the isolated-vertex table and checks the [joint pattern estimates](patterns.md). Optional final arguments select horizons, for example `bash replay.sh walk.txt prices 1 7`. With a subset the scalar step still reads all five saved logs. For the three-event theorem also verify the independent ingredients with `bash ../switch.sh walk.txt prices`.

To keep the accepted after-state vectors, set `EXPORT_HEIGHTS="$PWD/proposals"` before the Bash command on the same line. Use a new directory. Each `wN.bin` contains 359,225 rows of 16 native signed 32-bit intercepts with slope varying fastest. The after vector is an upper envelope at unmarked states for the special one-step fit, where the definition uses the old height there. The [physical tests](../eight/README.md) use the horizon-seven file.

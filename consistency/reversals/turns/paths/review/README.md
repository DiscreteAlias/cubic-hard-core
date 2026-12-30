# A sharper use of the same endpoint tests

At unit activity the [nine-path inequality](../README.md) holds with
$$
Q'=99929867/10^8
$$
in place of $Q=9993/10000$. In particular **$\Pr(E_9)>1/5258$ at zero score**. This improvement uses the existing verified endpoint tests. No new heights are needed. The key restriction is that at an interior maximum the derivative of the child bound has to match an available parent slope.

## Interpolation at an interior maximum

Write $B=10^8$, $H=13/20$, $M=13/4$, and $\delta=1/200$. Use the [ordinary marked test](../../audit/README.md#flags-slopes-and-integer-comparisons) on a cell $[L,R]$ with $R-L=\delta$. Put $p=P(s)$, $t=T(s)$, $p_0=P(L)$, $p_1=P(R)$. Take any selected child line $A(s)$ of slope $b$, and any parent line $D+at$. Define
$$
F(t)=p A(s),\qquad G(t)=F(t)-Q(D+at).
$$
At both endpoints $G\le-307/B$. The horizontal parent line gives $A(L)\le H/p_0$, so throughout the cell $A(s)\le H/p_0+M\delta$. Since $dp/dt=1-p$ and $ds/dt=-1/p$,
$$
F'(t)=(1-p)A(s)-b,\qquad
F''(t)=-(1-p)(A(s)+b/p).
$$
An endpoint maximum of $G$ already suffices. Otherwise at an interior maximum $F'=Qa$. Since $a\ge-9/8$ and $p_0-p_1\le\delta/4$,
$$
b\le b_*:=\min\{M,(1-p_0+\delta/4)(H/p_0+M\delta)+9Q/8\}.
$$

We bound the excess of $G$ over its chord by $|\Delta t|^2\sup(-G'')_+/8$, by subtracting a quadratic with the same curvature bound. The function $P$ is convex for $s\ge0$, so
$$
|\Delta t|=\int_L^R P(s)\,ds\le\delta(p_0+p_1)/2.
$$
Also
$$
\frac{p_1}{p_0}=\frac{1}{1+(1-p_0)(e^\delta-1)}\le\frac{1}{1+\delta/2},
\qquad p_0^2\frac{1-p_1}{p_1}\le\frac{p_0(1-p_0)}{1-\delta}.
$$
The second derivative loss is at most $(1-p_1)(H+M\delta p_0+b_*)/p_1$. Thus in grid units the excess is at most
$$
K p_0(1-p_0)(H+M\delta p_0+b_*),
\qquad K=\frac{B\delta^2}{8(1-\delta)}
\left(\frac{1+(1+\delta/2)^{-1}}{2}\right)^2.
$$

For $p_0\le47/200$ use $b_*\le M$ and the resulting bound increases up to the cut. For $p_0\ge47/200$ the second option gives
$$
K(1-p_0)\left[(1+\delta/4)H+
\big((1+\delta/4)M\delta+9Q/8\big)p_0\right].
$$
This quadratic decreases from the cut. Both bounds there are below $220.25$, checked by [rational arithmetic](scalar.py). Hence $G\le-(307-220.25)/B$ for every parent line, including a minimizing one. Since $133H<307-220.25$, the height $U(t)\le H$ satisfies $F\le Q'U$. Empty subsets follow immediately from positivity.

## Consequence for stationary laws

The original two-step estimate is unchanged and $\rho c^2<(Q')^2$. Thus the [variable-length decomposition](../README.md#counting-overlapping-visits) gives
$$
\sigma-\Pr(E_9)\log40+\Pr(L)\log c\le\log Q'.
$$
Indeed, use the mean conditional action as a Markov kernel on the full states and retain edge symbols on the path. Its marginal stays stationary. Conditional on the initial state each symbol prefix determines the next state, so the chain rule gives the sum of expected step entropies even if different symbols have equal successor states. Concavity bounds that sum below, after averaging, by $n\mathbb E H(a)$. In the log-sum inequality there are exactly $n-1$ possible pair starts and $n$ strict ancestors. The uniform endpoint factor disappears after dividing by $n$. Finally $40(Q')^{5258}<1$. The same interpolation applies to the [ordinary marked audit](../../audit/README.md) since $Q'>999/1000$, the rate already used for its excursion comparisons.

## Independent checks of the walk and mesh

The [forward calculation](forward.cpp) starts at row zero with just the back neighbor missing. At each edge add the previous vertex and all earlier directions to the absent sites, express the translated sites by dot products in the child frame and forget sites beyond radius seven. Intersect the results from incoming edges. Forgetting only weakens the invariant. Once the queue empties, check independently that the initial set holds, that each edge preserves the proposed sets and that every rejected step at a reachable row is absent. Thus induction along physical prefixes verifies the labeling, regardless of unreachable rows. A finite prefix of a limit state admits the same argument using one approximant with matching discrete marks. Each of the 64 possible turning cases with four arms also has its outgoing mask checked by computing distances from second neighbors to the other arms.

The optional [mesh check](scalar.py) bounds $e^s$ by positive terms through order 42 and an upper tail of one ninth of term 42. For $y=1/(1+2e^s)$ it uses $T(s)=2\operatorname{atanh}(y)$ through degree 31 with the geometric tail bound $2y^{33}/(33(1-y^2))$. These checks supplement the original [full sweeps](../README.md#replay).

From this directory use the same walk table as for the original sweeps.

~~~sh
python3 -IB scalar.py
python3 -IB ../../audit/grid.py > mesh.txt
python3 -IB scalar.py mesh.txt
g++ -std=c++17 -O3 forward.cpp -o forward
./forward /path/to/walk.txt
~~~

The [recorded output](verified.log) uses the walk with the digest in the [two-edge replay](../replay.sh).

A [second implementation of the endpoint inequalities](sweep.md) checks the exported heights directly by enumerating arm pairs and using rational line intersections.

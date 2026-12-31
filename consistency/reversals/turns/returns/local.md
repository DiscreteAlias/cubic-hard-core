# Even the optimal single-vertex bound stops at 16

At unit activity keep the [same walk rows and stopping choices](degree.md#the-relaxed-map). Retain the factor $\sqrt p$ at every vertex and allow the child occupations to range independently over $[1/33,1/2]$ afresh at every step. We can remove **all** losses in the local inequality from this calculation and it still fails to contract at horizon 17.

For nonnegative child inputs $b_i$ write $t_i=\sqrt{b_i}$, $x_i=\sqrt{p_i}$,
$P(x)=\prod_i(1-x_i^2)$ and $p(x)=P(x)/(1+P(x))$. The smallest valid bound on this domain is
$$
D(b)=\max_{x\in[1/\sqrt{33},1/\sqrt2]^d} p(x)\left(\sum_i t_i x_i\right)^2.
$$
Set $D=0$ for a leaf. Replace the local expression in the [curvature calculation](curvature.md) by $D$ and denote the new horizon map by $T_m$. It is monotone, positively homogeneous and nondecreasing in $m$. It is bounded above by the curvature map. Thus its upper bounds through 16 hold with the same weights.

**Obstruction.** There is a nonzero vector $z\ge0$ with
$$
T_{17}(z)\ge 1.02 z.
$$
For a positive vector $w$, scale $z$ up or down until $cz\le w$ with equality somewhere. At that coordinate $T_m(w)\ge1.02w$ for every $m\ge17$. This rules out contraction for any pointwise majorant of $D$ under the same assumptions. It does not address weights with a different dependence on occupation, or estimates that retain the same occupation as a child becomes a parent. The witnesses are choices in the relaxation and need not come from one induced region.

## An exact scalar optimizer

Assume $t\ne0$. For $L>0$ let
$$
x_i(L)=\operatorname{clip}_{[1/\sqrt{33},1/\sqrt2]}
\frac{2t_i}{L+\sqrt{L^2+4t_i^2}}.
$$
There is exactly one solution of
$$
L\big(1+P(x(L))\big)=\sum_i t_i x_i(L).
$$
The left side increases strictly from zero to infinity. The right side is positive and nonincreasing. At this solution $x(L)$ attains the maximum defining $D$.

Indeed, writing $S=\sum_i t_i x_i$ and $Z=-\sum_i\log(1-x_i^2)$, maximize the log amplitude
$$
F(x)=\log S-\tfrac12\log(1+e^Z).
$$
This is strictly concave. The derivative in coordinate $i$ is
$$
\partial_i F=\frac{t_i}{S}-\frac{x_i}{(1+P)(1-x_i^2)}.
$$
The formula for $x_i(L)$ sets this derivative to zero in the interior, nonpositive at the lower endpoint and nonnegative at the upper endpoint. These conditions suffice for a maximum.

An approximation can also supply an upper bound. The Hessian of $Z$ is at least $2I$, and the derivative of $\frac12\log(1+e^Z)$ in $Z$ is at least $1/4$. Hence $\nabla^2F\le-I/2$. At any trial point $y$ form $g$ from $\nabla F(y)$ by deleting outward components on the boundary. For every allowed $x$,
$$
F(x)-F(y)\le g\cdot(x-y)-\tfrac14\|x-y\|^2\le\|g\|^2.
$$
Consequently $D(b)\le p(y)S(y)^2/(1-2\|g\|^2)$ when $2\|g\|^2<1$, by $e^a\le1/(1-a)$ for $0\le a<1$. This estimate is optional. The obstruction only needs lower bounds.

## A certificate using rational trial points

The [checker](local.cpp) stores amplitudes $\sqrt b$ in units of $10^{-8}$. A trial uses $x_i=k_i/H$ with $H=32768$ and $5705\le k_i\le23170$. These two endpoint tests imply $1/33\le x_i^2\le1/2$. The proposed $k_i$ use the formula above with $L=\sqrt{\sum t_i^2}(0.86-0.4\sum t_i^2/(\sum t_i)^2)$ when $t\ne0$. Any trial in range works for the lower comparison.

For integer input amplitudes $t_i$ set $M=H^2$, $A=\sum_i t_i k_i$. Start $B=M$ and on coordinate $i$ replace $B$ by $\lfloor B(M-k_i^2)/M\rfloor$. Then $B/M\le P$. A proposed nonnegative integer amplitude $r$ is accepted only if
$$
r^2 M(M+B)\le A^2 B.
$$
This proves the lower comparison at the chosen point. Floating point only proposes witnesses. Inputs and accepted amplitudes are bounded by $2^{29}$, $A<2^{47}$ and $B\le2^{30}$. The product update fits in signed 64 bits and the last comparison and all squared ratios in signed 128 bits.

For each size try the largest continuing contributions with outgoing flag zero. Any four-child set that actually sends flags can use these continuing lower bounds, because a flagged state always permits continuation. Also try all available four-child sets with the actual flags. For a nonzero incoming symbol and flag, try the largest one and two contributions where flagged exits may stop. Try the largest three after omitting the forbidden symbol if there is one. Ties with padding zeros can be filled with real zero-valued exits since the allowed size is checked first. Each trial is dominated by a legal choice. No optimality of the trial or monotonicity of the rounded calculation is needed.

Start with all amplitudes one and use three passes of 17 steps, each pass beginning with zero continuation. If the input amplitudes are $a$ and the outputs are $c$, induction on the number of steps gives $c^2\le T_{17}(a^2)$ coordinatewise. On the last pass the checker verifies $100c_v^2\ge102a_v^2$ on every row and checks that $a$ has a positive entry. Thus $z=a^2$ proves the claim.

Use the [same verified walk table](degree.md#replay) and a GNU C++17 compiler.

~~~sh
g++ -O3 -std=c++17 local.cpp -o local
./local walk.txt
python3 -IB independent.py
~~~

The [recorded output](local.log) has minimum squared ratio at least $1021017/10^6$ on the last pass. The [independent rational calculation](independent.py) also checks the constants for the original [degree](degree.md) and [curvature](curvature.md) bounds and gap frequencies using the reported walk ratios. Its [results](independent.log) do not depend on the trial search.

## Restricting the terminal support

Let $E$ be the 75,475 walk rows with explicit examples of a completion, and let $\Pi_E$ set all other entries to zero. One can use $\Pi_E T_{17}\Pi_E$ in the obstruction above. In the checker, pass the binary indicator of $E$ as a second argument. Initialize with amplitude one on $E$ and zero elsewhere. After each 17-step pass, set the result outside $E$ to zero. The internal continuation calculation still uses every walk row.

The third pass verifies $100 c_v^2\ge102 a_v^2$ everywhere, with 75,472 positive input coordinates. Thus the obstruction holds even for weights tested only on $E$ and with every terminal contribution outside $E$ discarded. This statement concerns the projected relaxation. The separate finite regions realizing the endpoint labels do not supply a joint realization of a maximizing transition.

Use the mask produced by the [independent endpoint check](audit/README.md#replay) with the same walk. The [recorded run](projected.log) attains at least $1022339/10^6$ on the positive coordinates.

~~~sh
bash audit/replay.sh walk.txt endpoints.bin
./local walk.txt endpoints.bin
~~~
